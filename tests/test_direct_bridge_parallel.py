import errno
import json
import os
import random
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
import types
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "bin"))
import DirectBridge as db
from ExtensionFamilies import AttemptResult, atomic_json
from FamilyGap import run_gap
from FamilyTools import content_hash


def _dna(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def _wrap_fasta(seq, width=80):
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def _load_base_direct_bridge(rev="6443902b"):
    """Load the immutable base DirectBridge revision from git as an independent oracle."""
    try:
        src = subprocess.check_output(
            ["git", "-C", str(REPO_ROOT), "show", f"{rev}:bin/DirectBridge.py"],
            text=True,
            stderr=subprocess.DEVNULL,
        )
    except (OSError, subprocess.CalledProcessError):
        return None
    mod = types.ModuleType(f"DirectBridge_base_{rev}")
    mod.__file__ = str(REPO_ROOT / "bin" / f"DirectBridge_{rev}.py")
    exec(compile(src, mod.__file__, "exec"), mod.__dict__)
    return mod


class _MockResourceBroker:
    """Strict Unix-domain socket broker speaking SHARED-CONTRACT-perf-v1.md Section 2."""

    def __init__(
        self,
        sock_path,
        *,
        token="secret-token",
        grant_cpu=2,
        override_grant_cpu=None,
        override_peak_bytes=None,
        override_expires_mono=None,
        omit_grant_fields=(),
        queue_first_n=0,
        queue_attempts=None,
        deny_reason=None,
        unsupported_reason=None,
        reject_started=False,
        reject_finished=False,
        enforce_exit_proof=True,
        enforce_unique_key=True,
        close_immediately=False,
        malformed_json=False,
        unterminated_json=False,
        oversized_json=False,
        support_prepare=False,
        drop_grant_reply_once=False,
    ):
        self.sock_path = str(sock_path)
        self.token = token
        self.grant_cpu = grant_cpu
        self.override_grant_cpu = override_grant_cpu
        self.override_peak_bytes = override_peak_bytes
        self.override_expires_mono = override_expires_mono
        self.omit_grant_fields = set(omit_grant_fields)
        self.queue_first_n = queue_first_n
        self.queue_attempts = set(queue_attempts or ())
        self.deny_reason = deny_reason
        self.unsupported_reason = unsupported_reason
        self.reject_started = reject_started
        self.reject_finished = reject_finished
        self.enforce_exit_proof = enforce_exit_proof
        self.enforce_unique_key = enforce_unique_key
        self.close_immediately = close_immediately
        self.malformed_json = malformed_json
        self.unterminated_json = unterminated_json
        self.oversized_json = oversized_json
        self.support_prepare = support_prepare
        self.drop_grant_reply_once = drop_grant_reply_once
        self._dropped_grant = False
        self.requests = []
        self.prepare_msgs = []
        self.started_msgs = []
        self.finished_msgs = []
        self.active_leases = {}  # lease_id -> dict(key, pid, prep_id)
        self.pending_preps = {}  # prep_id -> dict(key)
        self._lock = threading.Lock()
        self._lease_seq = 0
        self._prep_seq = 0
        self._queued_sent = 0
        self._stop = threading.Event()
        self._server = None
        self._thread = None

    def __enter__(self):
        if os.path.exists(self.sock_path):
            os.unlink(self.sock_path)
        self._server = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
        self._server.bind(self.sock_path)
        os.chmod(self.sock_path, 0o700)
        self._server.listen(64)
        self._server.settimeout(0.05)
        self._thread = threading.Thread(target=self._serve, daemon=True)
        self._thread.start()
        return self

    def __exit__(self, exc_type, exc, tb):
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=3.0)
        if self._server is not None:
            self._server.close()
        if os.path.exists(self.sock_path):
            try:
                os.unlink(self.sock_path)
            except OSError:
                pass

    def _serve(self):
        while not self._stop.is_set():
            try:
                conn, _ = self._server.accept()
            except socket.timeout:
                continue
            except OSError:
                break
            with conn:
                if self.close_immediately:
                    continue
                buf = bytearray()
                while True:
                    chunk = conn.recv(4096)
                    if not chunk:
                        break
                    buf.extend(chunk)
                    if b"\n" in chunk:
                        break
                if not buf:
                    continue
                if self.malformed_json:
                    conn.sendall(b"not-valid-json\n")
                    continue
                if self.oversized_json:
                    conn.sendall((json.dumps({"status": "ok", "pad": "x" * 70000}) + "\n").encode("utf-8"))
                    continue
                msg = json.loads(bytes(buf).split(b"\n", 1)[0].decode("utf-8"))
                resp = self._handle(msg)
                if (
                    self.drop_grant_reply_once
                    and not self._dropped_grant
                    and isinstance(resp, dict)
                    and resp.get("status") == "grant"
                ):
                    self._dropped_grant = True
                    continue
                wire = json.dumps(resp).encode("utf-8")
                if not self.unterminated_json:
                    wire += b"\n"
                conn.sendall(wire)

    def _handle(self, msg):
        if msg.get("token") != self.token:
            return {"status": "denied", "reason": "invalid_token"}
        op = msg.get("op")
        with self._lock:
            if op == "prepare":
                if not self.support_prepare:
                    return {"status": "denied", "reason": "unknown_op"}
                self.prepare_msgs.append(msg)
                if self.deny_reason:
                    return {"status": "denied", "reason": self.deny_reason}
                if self.unsupported_reason:
                    return {
                        "status": "unsupported",
                        "reason": self.unsupported_reason,
                        "detail": "test cap",
                    }
                key = (msg["scope"], msg["attempt"], msg["stage"])
                self._prep_seq += 1
                pid_ticket = f"prep-{self._prep_seq}"
                self.pending_preps[pid_ticket] = {"key": key}
                return {"status": "ready", "prep_id": pid_ticket}
            if op == "release_prepare":
                if not self.support_prepare:
                    return {"status": "denied", "reason": "unknown_op"}
                self.pending_preps.pop(msg.get("prep_id"), None)
                return {"status": "ok"}
            if op == "request":
                self.requests.append(msg)
                if self.deny_reason:
                    return {"status": "denied", "reason": self.deny_reason}
                if self.unsupported_reason:
                    return {
                        "status": "unsupported",
                        "reason": self.unsupported_reason,
                        "detail": "test cap",
                    }
                key = (msg["scope"], msg["attempt"], msg["stage"])
                if self.enforce_unique_key and any(v["key"] == key for v in self.active_leases.values()):
                    return {"status": "denied", "reason": "already_granted"}
                if any(tag in msg["attempt"] for tag in self.queue_attempts):
                    return {"status": "queued", "reason": "memory_headroom", "retry_after": 0.02}
                if self._queued_sent < self.queue_first_n:
                    self._queued_sent += 1
                    return {"status": "queued", "reason": "memory_headroom", "retry_after": 0.02}
                bound_pid = None
                prep_id = msg.get("prep_id")
                if "ready_group" in msg:
                    if not self.support_prepare or prep_id not in self.pending_preps:
                        return {"status": "denied", "reason": "invalid_request"}
                    rg = msg["ready_group"]
                    bound_pid = int(rg["pid"])
                    self.pending_preps.pop(prep_id, None)
                self._lease_seq += 1
                lease_id = f"lease-{self._lease_seq}"
                granted = (
                    self.override_grant_cpu
                    if self.override_grant_cpu is not None
                    else min(int(msg["desired_cpu"]), self.grant_cpu)
                )
                expires = (
                    self.override_expires_mono
                    if self.override_expires_mono is not None
                    else (time.monotonic() + 60.0)
                )
                self.active_leases[lease_id] = {"key": key, "pid": bound_pid, "prep_id": prep_id}
                reply = {
                    "status": "grant",
                    "lease_id": lease_id,
                    "cpu": granted,
                    "peak_bytes": (
                        self.override_peak_bytes
                        if self.override_peak_bytes is not None
                        else int(msg["peak_bytes"])
                    ),
                    "epoch": 1,
                    "expires_mono": expires,
                    "source": "FastSample",
                    "headroom_bytes": 64 * 1024**3,
                }
                for f in self.omit_grant_fields:
                    reply.pop(f, None)
                return reply
            if op == "started":
                self.started_msgs.append(msg)
                if self.reject_started:
                    return {"status": "denied", "reason": "draining"}
                lid = msg["lease_id"]
                if lid not in self.active_leases:
                    return {"status": "denied", "reason": "unknown_lease"}
                self.active_leases[lid]["pid"] = int(msg["pid"])
                return {"status": "ok"}
            if op == "status":
                lid = msg.get("lease_id")
                return {
                    "status": "ok",
                    "total_cpu": 4,
                    "granted_cpu": 0,
                    "active_leases": len(self.active_leases),
                    "headroom_source": "FastSample",
                    "draining": False,
                    **({"cancelled": lid not in self.active_leases} if lid is not None else {}),
                }
            if op == "cancel":
                return {"status": "ok", "cancelled": 0}
            if op == "finished":
                self.finished_msgs.append(msg)
                if self.reject_finished:
                    return {"status": "denied", "reason": "exit_unverified"}
                lid = msg.get("lease_id")
                if lid is None and self.support_prepare and msg.get("prep_id"):
                    target_prep = msg["prep_id"]
                    target_key = (msg.get("scope"), msg.get("attempt"), msg.get("stage"))
                    for cand_lid, cand_entry in list(self.active_leases.items()):
                        if cand_entry.get("prep_id") == target_prep and cand_entry["key"] == target_key:
                            lid = cand_lid
                            break
                if lid is None:
                    return {"status": "denied", "reason": "invalid_request"}
                entry = self.active_leases.get(lid)
                if entry is None:
                    return {"status": "ok"}
                if self.enforce_exit_proof:
                    pid = entry["pid"]
                    if not pid or not db._pgid_gone(pid):
                        return {"status": "denied", "reason": "exit_unverified"}
                del self.active_leases[lid]
                return {"status": "ok"}
            return {"status": "denied", "reason": "unknown_op"}


@unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
class DirectBridgeParallelParityTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def _write_job(self, base_dir, name, left, right, extra=None):
        jdir = base_dir / name
        jdir.mkdir(parents=True, exist_ok=True)
        (jdir / "seqleft.fasta").write_text(f">{name}_L\n{left}\n")
        (jdir / "seqright.fasta").write_text(f">{name}_R\n{right}\n")
        job = {"job_name": name, "job_dir": str(jdir)}
        if extra:
            job.update(extra)
        return job

    def test_finding1_cross_library_colliding_id_repeat_tail_matches_base_oracle(self):
        """Finding 1: colliding ID across HiFi and ONT with repeat tail must match base 6443902b exactly."""
        base_db = _load_base_direct_bridge()
        self.assertIsNotNone(base_db, "base commit 6443902b must be readable from git")

        rng = random.Random(20261215)
        core = _dna(rng, 4500) + "C"
        tail = "TA" * 1400  # 2800 bp tandem repeat tail (> edge=500)
        left_wing = core + tail
        right_wing = "G" + _dna(rng, 4500)
        insert = _dna(rng, 1000)

        # HiFi molecule: exact core match -> certifies tandem alternative AND repeat_tail candidate.
        hifi_mol = core + tail + insert + right_wing
        # ONT molecule: SAME ID ("shared_mol"), same strand & physical cuts,
        # 1 bp mismatch at core[-1] so _core_anchor rejects ONT from producing its own
        # tandem certificate, while project() still accepts it as a repeat_tail candidate!
        ont_core = core[:-1] + ("A" if core[-1] != "A" else "T")
        ont_mol = ont_core + tail + insert + right_wing

        baseline = self.root / "baseline.fa"
        baseline.write_text(f">chr1\n{left_wing}{'N' * 100}{right_wing}\n")

        preproc = self.root / "preproc"
        pr_dir = preproc / "processed_reads"
        pr_dir.mkdir(parents=True)
        hifi_fa = pr_dir / "hifi_reads.fa"
        ont_fa = pr_dir / "ont_reads.fa"
        hifi_fa.write_text(f">shared_mol\n{hifi_mol}\n")
        ont_fa.write_text(f">shared_mol\n{ont_mol}\n")
        self.assertLess(hifi_fa.stat().st_size, 50_000)
        self.assertLess(ont_fa.stat().st_size, 50_000)

        # Controlled mapper emitting repeat-clipped L alignments (stopping at core end, clip=2800)
        # and exact R alignments so actual projection, census, tandem certification, and baseline
        # repeat-tail filtering execute end-to-end through batch_read_plan.
        stub_dir = self.root / "f1_stub"
        stub_dir.mkdir()
        stub = stub_dir / "minimap2"
        stub.write_text(
            f"#!{sys.executable}\n"
            "import sys\n"
            "args = sys.argv[1:]\n"
            "preset = args[args.index('-x') + 1]\n"
            "target, query = args[-2], args[-1]\n"
            "def read_fa(p):\n"
            "    recs, n, buf = [], None, []\n"
            "    for l in open(p):\n"
            "        if l.startswith('>'):\n"
            "            if n is not None: recs.append((n, ''.join(buf)))\n"
            "            n, buf = l[1:].split()[0], []\n"
            "        else: buf.append(l.strip())\n"
            "    if n is not None: recs.append((n, ''.join(buf)))\n"
            "    return recs\n"
            "trecs = read_fa(target)\n"
            "qrecs = read_fa(query)\n"
            f"core_len = {len(core)}\n"
            f"r_len = {len(right_wing)}\n"
            "eqx = '--eqx' in args\n"
            "for tname, tseq in trecs:\n"
            "    for qn, qseq in qrecs:\n"
            "        ql = len(qseq)\n"
            "        if tname.endswith('L'):\n"
            "            cg = (f'{core_len}=' if qseq[:core_len] == tseq[:core_len] else f'{core_len-1}=1X')\n"
            "            m = core_len if qseq[:core_len] == tseq[:core_len] else core_len - 1\n"
            "            extra = f'\\tcg:Z:{cg}' if eqx else ''\n"
            "            print(f'{qn}\\t{ql}\\t0\\t{core_len}\\t+\\t{tname}\\t{len(tseq)}\\t0\\t{core_len}\\t{m}\\t{core_len}\\t60{extra}')\n"
            "        elif tname.endswith('R'):\n"
            "            qs = ql - r_len\n"
            "            extra = f'\\tcg:Z:{r_len}=' if eqx else ''\n"
            "            print(f'{qn}\\t{ql}\\t{qs}\\t{ql}\\t+\\t{tname}\\t{len(tseq)}\\t0\\t{r_len}\\t{r_len}\\t{r_len}\\t60{extra}')\n"
        )
        os.chmod(stub, 0o755)
        stub_path = str(stub_dir) + os.pathsep + os.environ.get("PATH", "")

        base_dir = self.root / "f1_base"
        ser_dir = self.root / "f1_ser"
        par_dir = self.root / "f1_par"
        base_jobs = [self._write_job(base_dir, "g1", left_wing, right_wing)]
        ser_jobs = [self._write_job(ser_dir, "g1", left_wing, right_wing)]
        par_jobs = [self._write_job(par_dir, "g1", left_wing, right_wing)]

        active_libs = 0
        max_active_libs = 0
        lib_lock = threading.Lock()
        real_scan = db.scan

        def traced_scan(*args, **kwargs):
            nonlocal active_libs, max_active_libs
            with lib_lock:
                active_libs += 1
                max_active_libs = max(max_active_libs, active_libs)
            try:
                time.sleep(0.05)
                return real_scan(*args, **kwargs)
            finally:
                with lib_lock:
                    active_libs -= 1

        with patch.dict(os.environ, {"PATH": stub_path}, clear=False):
            base_db.batch_read_plan(base_jobs, preproc, 500, 200000, 1, base_dir, baseline=baseline)
            db.batch_read_plan(ser_jobs, preproc, 500, 200000, 1, ser_dir, baseline=baseline, parallel=False)
            with patch.object(db, "scan", side_effect=traced_scan):
                db.batch_read_plan(par_jobs, preproc, 500, 200000, 4, par_dir, baseline=baseline, parallel=True)

        self.assertEqual(max_active_libs, 2, "HiFi and ONT must execute concurrently during parallel batch_read_plan")

        base_plan = json.loads((base_dir / "g1" / "read-bridge-plan.json").read_text())
        ser_plan = json.loads((ser_dir / "g1" / "read-bridge-plan.json").read_text())
        par_plan = json.loads((par_dir / "g1" / "read-bridge-plan.json").read_text())

        # Confirm the fixture exercises cross-library proof coupling:
        # only HiFi certifies the tandem alternative, yet BOTH [hifi, ont] survive!
        self.assertEqual([a["source"]["platform"] for a in base_plan["tandem_alternatives"]], ["hifi"])
        self.assertEqual([c["platform"] for c in base_plan["candidates"]], ["hifi", "ont"])
        # The new plan binds pool identity in addition to the legacy size.
        # Extend the oracle from fixture bytes; compare every other field unchanged.
        for platform, path in [('hifi',hifi_fa), ('ont',ont_fa)]:
            base_plan['pools'][platform]['sha256'] = content_hash(path)
        self.assertEqual(ser_plan, base_plan)
        self.assertEqual(par_plan, base_plan)

    def test_finding2_multipart_wrapper_declines_chunking_and_preserves_order(self):
        """Finding 2: sparse multipart wrapper (-I 1 -K 1) must decline chunking and match serial PAF order."""
        rng = random.Random(20261216)
        real_mm2 = shutil.which("minimap2")
        self.assertIsNotNone(real_mm2)

        # Two 2,300-base targets per side; two queries in reverse target order (qb matches w1, qa matches w0).
        w0L, w0R = _dna(rng, 2300), _dna(rng, 2300)
        w1L, w1R = _dna(rng, 2300), _dna(rng, 2300)
        qa = w0L + _dna(rng, 400) + w0R
        qb = w1L + _dna(rng, 400) + w1R

        pool = self.root / "mp_pool.fa"
        # Put qb FIRST in query FASTA, qa SECOND. Under -I 1, target part 0 is w0 (emits qa),
        # target part 1 is w1 (emits qb) -> native multipart PAF order is [qa, qb], NOT [qb, qa]!
        pool.write_text(f">qb\n{qb}\n>qa\n{qa}\n")
        self.assertLess(pool.stat().st_size, 50_000)
        wings = {"g0": (w0L, w0R), "g1": (w1L, w1R)}

        wrap_dir = self.root / "wrap_mp"
        wrap_dir.mkdir()
        wrapper = wrap_dir / "minimap2"
        wrapper.write_text(f"#!/bin/sh\nexec {real_mm2} -I 1 -K 1 \"$@\"\n")
        os.chmod(wrapper, 0o755)
        new_path = str(wrap_dir) + os.pathsep + os.environ.get("PATH", "")

        with patch.dict(os.environ, {"PATH": new_path}, clear=False):
            ser_pafs = {}
            ser_found = db.scan(pool, wings, "external", 500, 200000, 1, self.root, parallel=False, paf_out=ser_pafs)
            # Confirm native multipart order really flipped query order to [qa, qb]!
            self.assertEqual([l.split("\t")[0] for l in ser_pafs["screen_L.paf"].decode().splitlines()], ["qa", "qb"])
            self.assertEqual([l.split("\t")[0] for l in ser_pafs["screen_R.paf"].decode().splitlines()], ["qa", "qb"])

            par_pafs = {}
            with patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000):
                par_found = db.scan(pool, wings, "external", 500, 200000, 4, self.root, parallel=True, paf_out=par_pafs)
            self.assertEqual(par_pafs, ser_pafs)
            self.assertEqual(dict(par_found), dict(ser_found))

        # Control: a benign wrapper injecting -f 0.0002 (not -I) qualifies as single-part and chunks identically.
        shim_dir = self.root / "wrap_shim"
        shim_dir.mkdir()
        shim = shim_dir / "minimap2"
        shim.write_text(f"#!/bin/sh\nexec {real_mm2} -f 0.0002 \"$@\"\n")
        os.chmod(shim, 0o755)
        shim_path = str(shim_dir) + os.pathsep + os.environ.get("PATH", "")
        with patch.dict(os.environ, {"PATH": shim_path}, clear=False):
            ser_shim = {}
            par_shim = {}
            db.scan(pool, wings, "external", 500, 200000, 1, self.root, parallel=False, paf_out=ser_shim)
            with patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000):
                db.scan(pool, wings, "external", 500, 200000, 4, self.root, parallel=True, paf_out=par_shim)
            self.assertEqual(par_shim, ser_shim)

    def test_finding3_fail_fast_cancels_running_queued_and_unstarted_siblings(self):
        """Finding 3: failure cancels running, queued, and not-yet-started siblings immediately in both modes."""
        # 1) Standalone wave: job 0 sleeps 2s and writes marker; job 1 exits 17 immediately.
        marker = self.root / "slow_completed.flag"
        stub_dir = self.root / "stub_f3"
        stub_dir.mkdir()
        stub = stub_dir / "minimap2"
        stub.write_text(
            f"#!{sys.executable}\n"
            "import sys, time\n"
            "target = sys.argv[-2]\n"
            "if 'fail' in target:\n"
            "    sys.exit(17)\n"
            "time.sleep(2.5)\n"
            f"open({str(marker)!r}, 'w').write('done')\n"
        )
        os.chmod(stub, 0o755)
        f_slow = self.root / "slow_target.fa"
        f_fail = self.root / "fail_target.fa"
        f_slow.write_text(">a\nACGT\n")
        f_fail.write_text(">b\nACGT\n")

        stub_path = str(stub_dir) + os.pathsep + os.environ.get("PATH", "")
        with patch.dict(os.environ, {"PATH": stub_path}, clear=False):
            t0 = time.monotonic()
            with self.assertRaises(subprocess.CalledProcessError) as ctx:
                db._run_minimap2_wave(
                    [
                        ("slow_side", f_slow, f_slow, self.root / "s.paf", "asm20", ()),
                        ("fail_side", f_fail, f_fail, self.root / "f.paf", "asm20", ()),
                    ],
                    2,
                    parallel=True,
                )
            elapsed = time.monotonic() - t0
            self.assertEqual(ctx.exception.returncode, 17)
            self.assertLess(elapsed, 1.5, f"Wave did not fail fast: elapsed={elapsed:.2f}s")
            self.assertFalse(marker.exists(), "Slow sibling should have been terminated before writing marker")

            # 2) Cross-library cancellation in scan_libraries: HiFi sleeps, ONT fails immediately.
            marker_lib = self.root / "hifi_lib_completed.flag"
            stub.write_text(
                f"#!{sys.executable}\n"
                "import sys, time\n"
                "if 'map-ont' in sys.argv:\n"
                "    sys.exit(19)\n"
                "time.sleep(2.5)\n"
                f"open({str(marker_lib)!r}, 'w').write('done')\n"
            )
            p_hf = self.root / "hf.fa"
            p_ont = self.root / "ont.fa"
            p_hf.write_text(">h\nACGT\n")
            p_ont.write_text(">o\nACGT\n")
            t0 = time.monotonic()
            with self.assertRaises(subprocess.CalledProcessError) as ctx2:
                db.scan_libraries(
                    [("hifi", p_hf), ("ont", p_ont)],
                    {"g": ("ACGT" * 20, "TGCA" * 20)},
                    500,
                    200000,
                    2,
                    self.root,
                    parallel=True,
                )
            elapsed2 = time.monotonic() - t0
            self.assertEqual(ctx2.exception.returncode, 19)
            self.assertLess(elapsed2, 1.5, f"scan_libraries did not fail fast: elapsed={elapsed2:.2f}s")
            self.assertFalse(marker_lib.exists(), "Running sibling library was not cancelled")

            # 3) Broker mode: running sibling + permanently-queued sibling + failing sibling + unstarted sibling.
            marker_brk = self.root / "broker_slow.flag"
            marker_unstarted = self.root / "broker_unstarted.flag"
            stub.write_text(
                f"#!{sys.executable}\n"
                "import sys, time\n"
                "t = sys.argv[-2]\n"
                "if 'fail' in t:\n"
                "    time.sleep(0.15)\n"
                "    sys.exit(23)\n"
                "if 'unstarted' in t:\n"
                f"    open({str(marker_unstarted)!r}, 'w').write('ran')\n"
                "    sys.exit(0)\n"
                "time.sleep(3.0)\n"
                f"open({str(marker_brk)!r}, 'w').write('done')\n"
            )
            f_unstarted = self.root / "unstarted.fa"
            f_unstarted.write_text(">u\nACGT\n")
            sock = self.root / "f3_broker.sock"
            with _MockResourceBroker(sock, token="t3", grant_cpu=1, queue_attempts={"queued_job"}) as brk:
                with patch.dict(
                    os.environ,
                    {
                        "CGAT_RESOURCE_BROKER": str(sock),
                        "CGAT_RESOURCE_TOKEN": "t3",
                        "CGAT_RESOURCE_SCOPE": "gap.degap:f3",
                    },
                    clear=False,
                ):
                    t0 = time.monotonic()
                    with self.assertRaises(subprocess.CalledProcessError) as ctx3:
                        db._run_minimap2_wave(
                            [
                                ("running_job", f_slow, f_slow, self.root / "b1.paf", "asm20", ()),
                                ("queued_job", f_slow, f_slow, self.root / "b2.paf", "asm20", ()),
                                ("failing_job", f_fail, f_fail, self.root / "b3.paf", "asm20", ()),
                                ("unstarted_job", f_unstarted, f_unstarted, self.root / "b4.paf", "asm20", ()),
                            ],
                            3,
                            parallel=True,
                        )
                    elapsed3 = time.monotonic() - t0
                    self.assertEqual(ctx3.exception.returncode, 23)
                    self.assertLess(elapsed3, 2.0, f"Broker wave did not fail fast: elapsed={elapsed3:.2f}s")
                    self.assertFalse(marker_brk.exists(), "Broker-supervised running sibling was not cancelled")
                    self.assertFalse(marker_unstarted.exists(), "Not-yet-started sibling should not launch")
                    self.assertEqual(len(brk.active_leases), 0, f"Stranded leases after cancel: {brk.active_leases}")

    def test_finding4_guardian_exit_proof_grandchildren_absent_exe_denied_started(self):
        """Finding 4: verified process-group exit proof on already-exited leader, SIGTERM-resistant grandchild, absent exe, denied started, rejected finished."""
        sock = self.root / "f4_broker.sock"

        # A) Already-exited leader (exit 17) with live SIGTERM-resistant grandchild
        gc_pid_file = self.root / "gc.pid"
        stub_gc = self.root / "stub_gc.py"
        stub_gc.write_text(
            "import signal, subprocess, sys, time\n"
            "gc = subprocess.Popen([sys.executable, '-c', "
            "'import signal, time; signal.signal(signal.SIGTERM, signal.SIG_IGN); time.sleep(60)'])\n"
            f"open({str(gc_pid_file)!r}, 'w').write(str(gc.pid))\n"
            "sys.exit(17)\n"
        )
        with _MockResourceBroker(sock, token="t4", grant_cpu=1, enforce_exit_proof=True) as brk:
            client = db._BrokerClient(sock, "t4", "gap.degap:f4")
            with self.assertRaises(subprocess.CalledProcessError) as ctx:
                client.run_supervised(
                    lambda cpu: [sys.executable, str(stub_gc)],
                    attempt="directbridge.gc",
                    stage="minimap2",
                    desired_cpu=1,
                    peak_bytes=256 * 1024 * 1024,
                    scratch_bytes=1024 * 1024,
                    stdout_path=self.root / "gc.out",
                )
            self.assertEqual(ctx.exception.returncode, 17)
            gc_pid = int(gc_pid_file.read_text().strip())
            with self.assertRaises(ProcessLookupError):
                os.kill(gc_pid, 0)
            self.assertEqual(len(brk.active_leases), 0)

            # B) Absent executable -> exits 127 inside gated leader, releases lease cleanly
            with self.assertRaises(subprocess.CalledProcessError) as ctx_miss:
                client.run_supervised(
                    lambda cpu: ["/nonexistent/minimap2_absent_test"],
                    attempt="directbridge.absent",
                    stage="minimap2",
                    desired_cpu=1,
                    peak_bytes=256 * 1024 * 1024,
                    scratch_bytes=1024 * 1024,
                    stdout_path=self.root / "absent.out",
                )
            self.assertEqual(ctx_miss.exception.returncode, 127)
            self.assertEqual(len(brk.active_leases), 0)

        # C) Denied started registration -> native argv must NEVER execute
        ran_marker = self.root / "should_not_run.flag"
        with _MockResourceBroker(sock, token="t4", grant_cpu=1, reject_started=True):
            client = db._BrokerClient(sock, "t4", "gap.degap:f4")
            with self.assertRaisesRegex(db.BrokerUnavailableError, "started"):
                client.run_supervised(
                    lambda cpu: [sys.executable, "-c", f"open({str(ran_marker)!r}, 'w').write('x')"],
                    attempt="directbridge.denied_start",
                    stage="minimap2",
                    desired_cpu=1,
                    peak_bytes=256 * 1024 * 1024,
                    scratch_bytes=1024 * 1024,
                    stdout_path=self.root / "denied.out",
                )
            self.assertFalse(ran_marker.exists(), "Pre-exec gate must block command when started is denied")

        # D) Rejected finished -> NEVER suppressed, raises BrokerUnavailableError
        with _MockResourceBroker(sock, token="t4", grant_cpu=1, reject_finished=True):
            client = db._BrokerClient(sock, "t4", "gap.degap:f4")
            with self.assertRaisesRegex(db.BrokerUnavailableError, "finished"):
                client.run_supervised(
                    lambda cpu: [sys.executable, "-c", "pass"],
                    attempt="directbridge.rej_fin",
                    stage="minimap2",
                    desired_cpu=1,
                    peak_bytes=256 * 1024 * 1024,
                    scratch_bytes=1024 * 1024,
                    stdout_path=self.root / "rej_fin.out",
                )

    def test_finding5_concurrent_same_scope_workers_use_distinct_attempt_ids(self):
        """Finding 5: two concurrent gap workers sharing CGAT_RESOURCE_SCOPE must not collide on broker attempt key."""
        rng = random.Random(20261217)
        wL, wR = _dna(rng, 4200), _dna(rng, 4200)
        pool = self.root / "f5_pool.fa"
        pool.write_text(f">m1\n{wL + _dna(rng, 800) + wR}\n")
        self.assertLess(pool.stat().st_size, 50_000)

        sock = self.root / "f5_broker.sock"
        with _MockResourceBroker(sock, token="t5", grant_cpu=2, enforce_unique_key=True) as brk:
            with patch.dict(
                os.environ,
                {
                    "CGAT_RESOURCE_BROKER": str(sock),
                    "CGAT_RESOURCE_TOKEN": "t5",
                    "CGAT_RESOURCE_SCOPE": "gap.degap:shared_scope",
                },
                clear=False,
            ):
                errors = []

                def run_worker(idx):
                    try:
                        paf = self.root / f"polish_{idx}.paf"
                        db._run_minimap2_wave(
                            [("directbridge.polish.screen", pool, pool, paf, "map-ont", ())],
                            1,
                            parallel=False,
                        )
                    except BaseException as exc:
                        errors.append(exc)

                threads = [threading.Thread(target=run_worker, args=(i,)) for i in range(2)]
                for t in threads:
                    t.start()
                for t in threads:
                    t.join()
                self.assertEqual(errors, [])
                self.assertEqual(len(brk.requests), 2)
                self.assertEqual(len({r["attempt"] for r in brk.requests}), 2)
                self.assertEqual(len(brk.active_leases), 0)

        # Verify queued retries of ONE command reuse the exact same attempt ID
        with _MockResourceBroker(sock, token="t5", grant_cpu=1, queue_first_n=2, enforce_unique_key=True) as brk:
            client = db._BrokerClient(sock, "t5", "gap.degap:retry_scope")
            client.run_supervised(
                lambda cpu: [sys.executable, "-c", "pass"],
                attempt="directbridge.retry_unit",
                stage="minimap2",
                desired_cpu=1,
                peak_bytes=256 * 1024 * 1024,
                scratch_bytes=1024 * 1024,
                stdout_path=self.root / "retry.out",
            )
            self.assertEqual(len(brk.requests), 3)
            self.assertEqual(len({r["attempt"] for r in brk.requests}), 1)

    def test_finding6_invalid_broker_config_and_malformed_or_unbounded_replies(self):
        """Finding 6: blank/relative config, missing token, unterminated/oversized frames, unbounded CPU, bool CPU, expired grant all fail closed."""
        # 1) Absent CGAT_RESOURCE_BROKER -> None (standalone)
        self.assertIsNone(db._BrokerClient.from_env({}))

        # 2) Present-but-invalid env configs -> BrokerUnavailableError (never standalone fallback)
        bad_envs = [
            {"CGAT_RESOURCE_BROKER": "", "CGAT_RESOURCE_TOKEN": "tok"},
            {"CGAT_RESOURCE_BROKER": "   ", "CGAT_RESOURCE_TOKEN": "tok"},
            {"CGAT_RESOURCE_BROKER": "relative/broker.sock", "CGAT_RESOURCE_TOKEN": "tok"},
            {"CGAT_RESOURCE_BROKER": " /abs/broker.sock ", "CGAT_RESOURCE_TOKEN": "tok"},
            {"CGAT_RESOURCE_BROKER": "/abs/broker.sock"},
            {"CGAT_RESOURCE_BROKER": "/abs/broker.sock", "CGAT_RESOURCE_TOKEN": ""},
            {"CGAT_RESOURCE_BROKER": "/abs/broker.sock", "CGAT_RESOURCE_TOKEN": "tok", "CGAT_RESOURCE_SCOPE": "   "},
        ]
        for env in bad_envs:
            with self.subTest(env=env):
                with self.assertRaises(db.BrokerUnavailableError):
                    db._BrokerClient.from_env(env)

        sock = self.root / "f6_broker.sock"
        # 3) Unterminated JSON at EOF (missing trailing '\n')
        with _MockResourceBroker(sock, token="t6", unterminated_json=True):
            client = db._BrokerClient(sock, "t6", "gap.degap:f6")
            with self.assertRaisesRegex(db.BrokerUnavailableError, "Incomplete"):
                client.acquire(attempt="a1", stage="minimap2", desired_cpu=1, peak_bytes=1024)

        # 4) Oversized JSON line
        with _MockResourceBroker(sock, token="t6", oversized_json=True):
            client = db._BrokerClient(sock, "t6", "gap.degap:f6")
            with self.assertRaisesRegex(db.BrokerUnavailableError, "oversized"):
                client.acquire(attempt="a2", stage="minimap2", desired_cpu=1, peak_bytes=1024)

        # 5) Out-of-bounds CPU (cpu=8 when desired_cpu=1), cpu=0, cpu=True (bool!)
        for bad_cpu in (8, 0, True, "1"):
            with self.subTest(bad_cpu=bad_cpu):
                with _MockResourceBroker(sock, token="t6", override_grant_cpu=bad_cpu):
                    client = db._BrokerClient(sock, "t6", "gap.degap:f6")
                    with self.assertRaisesRegex(db.BrokerUnavailableError, "out of bounds"):
                        client.acquire(attempt="a3", stage="minimap2", desired_cpu=1, peak_bytes=1024)

        # 6) Expired grant (expires_mono already in the past)
        with _MockResourceBroker(sock, token="t6", override_expires_mono=time.monotonic() - 1.0):
            client = db._BrokerClient(sock, "t6", "gap.degap:f6")
            with self.assertRaisesRegex(db.BrokerUnavailableError, "expired"):
                client.acquire(attempt="a4", stage="minimap2", desired_cpu=1, peak_bytes=1024)

        # 7) Missing required grant fields (including headroom_bytes!)
        for missing_field in ("lease_id", "peak_bytes", "epoch", "expires_mono", "source", "headroom_bytes"):
            with self.subTest(missing_field=missing_field):
                with _MockResourceBroker(sock, token="t6", omit_grant_fields=(missing_field,)):
                    client = db._BrokerClient(sock, "t6", "gap.degap:f6")
                    with self.assertRaises(db.BrokerUnavailableError):
                        client.acquire(attempt="a5", stage="minimap2", desired_cpu=1, peak_bytes=1024)

    def test_r2_finding1_conditional_cigar_wrapper_declines_chunking(self):
        """R2 Finding 1: wrapper injecting -I 1 -K 1 ONLY on -c must decline Pass 2 chunking and match serial PAFs."""
        rng = random.Random(20261219)
        real_mm2 = shutil.which("minimap2")
        self.assertIsNotNone(real_mm2)

        w0L, w0R = _dna(rng, 2300), _dna(rng, 2300)
        w1L, w1R = _dna(rng, 2300), _dna(rng, 2300)
        qa = w0L + _dna(rng, 400) + w0R
        qb = w1L + _dna(rng, 400) + w1R
        pool = self.root / "cond_c_pool.fa"
        pool.write_text(f">qb\n{qb}\n>qa\n{qa}\n")
        self.assertLess(pool.stat().st_size, 50_000)
        wings = {"g0": (w0L, w0R), "g1": (w1L, w1R)}

        # Conditional wrapper: uses normal -I on Pass 1 screen, but injects -I 1 -K 1 when -c is passed (Pass 2)!
        wrap_dir = self.root / "wrap_cond_c"
        wrap_dir.mkdir()
        wrapper = wrap_dir / "minimap2"
        wrapper.write_text(
            "#!/bin/sh\n"
            "for arg in \"$@\"; do\n"
            "  if [ \"$arg\" = \"-c\" ]; then\n"
            f"    exec {real_mm2} -I 1 -K 1 \"$@\"\n"
            "  fi\n"
            "done\n"
            f"exec {real_mm2} \"$@\"\n"
        )
        os.chmod(wrapper, 0o755)

        # Direct transparency check assertions
        self.assertTrue(db._is_transparent_minimap2_exe(real_mm2))
        self.assertFalse(db._is_transparent_minimap2_exe(str(wrapper)))

        cond_path = str(wrap_dir) + os.pathsep + os.environ.get("PATH", "")
        with patch.dict(os.environ, {"PATH": cond_path}, clear=False):
            ser_pafs = {}
            ser_found = db.scan(pool, wings, "external", 500, 200000, 1, self.root, parallel=False, paf_out=ser_pafs)
            # Confirm Pass 1 was [qb, qa] while Pass 2 (-c) flipped to [qa, qb]
            self.assertEqual([l.split("\t")[0] for l in ser_pafs["screen_L.paf"].decode().splitlines()], ["qb", "qa"])
            self.assertEqual([l.split("\t")[0] for l in ser_pafs["align_asm20_L.paf"].decode().splitlines()], ["qa", "qb"])

            par_pafs = {}
            with patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000):
                par_found = db.scan(pool, wings, "external", 500, 200000, 4, self.root, parallel=True, paf_out=par_pafs)
            self.assertEqual(par_pafs, ser_pafs)
            self.assertEqual(dict(par_found), dict(ser_found))

    def test_r2_finding2_guardian_startup_cancel_never_runs_command(self):
        """R2 Finding 2: back-to-back spec + cancel byte before guardian reads must never run the marker command."""
        sock = self.root / "r2_f2.sock"
        for mode, broker_kw in (
            ("granting", {"token": "t2", "grant_cpu": 1}),
            ("indefinitely_queued", {"token": "t2", "grant_cpu": 1, "queue_attempts": {"startup_cancel"}}),
        ):
            with self.subTest(mode=mode):
                marker = self.root / f"should_never_exist_{mode}.flag"
                with _MockResourceBroker(sock, **broker_kw) as brk:
                    parent_sock, child_sock = socket.socketpair()
                    with parent_sock, child_sock:
                        gproc = subprocess.Popen(
                            [
                                sys.executable,
                                "-B",
                                os.path.abspath(db.__file__),
                                "--broker-guardian",
                                str(child_sock.fileno()),
                            ],
                            pass_fds=(child_sock.fileno(),),
                            start_new_session=True,
                        )
                        child_sock.close()
                        spec_bytes = db._encode_json_line(
                            {
                                "address": str(sock),
                                "token": "t2",
                                "scope": "gap.degap:r2f2",
                                "attempt": f"startup_cancel_{mode}",
                                "stage": "minimap2",
                                "min_cpu": 1,
                                "desired_cpu": 1,
                                "peak_bytes": 256 * 1024 * 1024,
                                "scratch_bytes": 1024 * 1024,
                                "caller_pid": os.getpid(),
                                "cmd_template": [
                                    sys.executable,
                                    "-c",
                                    f"open({str(marker)!r}, 'w').write('ran')",
                                ],
                                "cpu_sentinel": "__CGAT_GRANTED_CPU__",
                            }
                        )
                        # Send spec AND cancel back-to-back before guardian reads!
                        parent_sock.sendall(spec_bytes)
                        parent_sock.sendall(b"C")
                        t0 = time.monotonic()
                        result = db._read_raw_json_line(parent_sock)
                        elapsed = time.monotonic() - t0
                        gproc.wait(timeout=5.0)
                    self.assertTrue(result.get("cancelled"), f"Lost early cancel ({mode}): {result}")
                    self.assertLess(elapsed, 2.0)
                    self.assertFalse(marker.exists(), f"Command executed despite startup cancel ({mode})")
                    self.assertEqual(len(brk.active_leases), 0)

    def test_r2_finding3_os_spawn_failure_never_strands_lease(self):
        """R2 Finding 3: OS spawn failure (EAGAIN) before exec must acquire 0 leases and strand 0 leases."""
        sock = self.root / "r2_f3.sock"
        with _MockResourceBroker(sock, token="t3", grant_cpu=1) as brk:
            parent_sock, child_sock = socket.socketpair()
            with parent_sock, child_sock:
                with patch.object(
                    db.subprocess, "Popen", side_effect=BlockingIOError(errno.EAGAIN, "Resource temporarily unavailable")
                ):
                    spec = {
                        "address": str(sock),
                        "token": "t3",
                        "scope": "gap.degap:r2f3",
                        "attempt": "eagain_spawn",
                        "stage": "minimap2",
                        "min_cpu": 1,
                        "desired_cpu": 1,
                        "peak_bytes": 256 * 1024 * 1024,
                        "scratch_bytes": 1024 * 1024,
                        "caller_pid": os.getppid(),
                        "cmd_template": [sys.executable, "-c", "pass"],
                        "cpu_sentinel": "__CGAT_GRANTED_CPU__",
                    }
                    with self.assertRaises(BlockingIOError):
                        db._run_broker_guardian(child_sock, spec)
            self.assertEqual(len(brk.requests), 0, "Guardian must pre-spawn gated child BEFORE requesting a lease")
            self.assertEqual(len(brk.active_leases), 0)

    def test_r2_finding4_standalone_driver_sigterm_terminates_mapper(self):
        """R2 Finding 4: sending SIGTERM to standalone driver process group must terminate mapper before delayed write."""
        import signal

        ready_flag = self.root / "mapper_ready.pid"
        done_flag = self.root / "mapper_delayed_done.flag"
        mapper_stub = self.root / "slow_mapper.py"
        mapper_stub.write_text(
            "import os, time\n"
            f"open({str(ready_flag)!r}, 'w').write(str(os.getpid()))\n"
            "time.sleep(2.5)\n"
            f"open({str(done_flag)!r}, 'w').write('should_not_exist')\n"
        )
        driver_script = self.root / "standalone_driver.py"
        driver_script.write_text(
            f"import sys\nsys.path.insert(0, {str(REPO_ROOT / 'bin')!r})\n"
            "import DirectBridge as db\n"
            f"db._run_standalone_process([sys.executable, {str(mapper_stub)!r}], stdout_path={str(self.root / 'out.paf')!r})\n"
        )

        driver = subprocess.Popen([sys.executable, str(driver_script)], start_new_session=True)
        try:
            deadline = time.monotonic() + 5.0
            while not ready_flag.exists() and time.monotonic() < deadline:
                time.sleep(0.02)
            self.assertTrue(ready_flag.exists(), "Standalone mapper never reported ready")
            mapper_pid = int(ready_flag.read_text().strip())
            os.killpg(driver.pid, signal.SIGTERM)
            rc = driver.wait(timeout=5.0)
            self.assertEqual(rc, -signal.SIGTERM)
            # Allow bounded cleanup time for guardian drain, then verify mapper is dead and never wrote done_flag.
            end = time.monotonic() + 2.0
            alive = True
            while time.monotonic() < end:
                try:
                    os.kill(mapper_pid, 0)
                    time.sleep(0.02)
                except ProcessLookupError:
                    alive = False
                    break
            self.assertFalse(alive, f"Standalone mapper pid={mapper_pid} survived driver SIGTERM!")
            time.sleep(0.3)
            self.assertFalse(done_flag.exists(), "Standalone mapper continued writing after driver SIGTERM!")
        finally:
            if driver.poll() is None:
                try:
                    os.killpg(driver.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                driver.wait(timeout=3.0)

    def test_r2_finding5_undersized_peak_and_missing_headroom_fail_closed(self):
        """R2 Finding 5: 1-byte peak grant for 1 GiB request or missing headroom_bytes must fail closed and retire lease without running command."""
        sock = self.root / "r2_f5.sock"
        gib = 1 << 30

        # Case 1: 1-byte peak_bytes grant for 1 GiB request
        marker1 = self.root / "undersized_peak_ran.flag"
        with _MockResourceBroker(sock, token="t5", grant_cpu=1, override_peak_bytes=1) as brk:
            client = db._BrokerClient(sock, "t5", "gap.degap:r2f5")
            with self.assertRaisesRegex(db.BrokerUnavailableError, "peak_bytes"):
                client.run_supervised(
                    lambda cpu: [sys.executable, "-c", f"open({str(marker1)!r}, 'w').write('bad')"],
                    attempt="directbridge.undersized",
                    stage="minimap2",
                    desired_cpu=1,
                    peak_bytes=gib,
                    scratch_bytes=1024 * 1024,
                    stdout_path=self.root / "f5_1.out",
                )
            self.assertFalse(marker1.exists(), "Command must never run on undersized peak_bytes grant")
            self.assertEqual(len(brk.active_leases), 0, "Rejected grant reservation must be retired cleanly")

        # Case 2: missing headroom_bytes in grant
        marker2 = self.root / "missing_headroom_ran.flag"
        with _MockResourceBroker(sock, token="t5", grant_cpu=1, omit_grant_fields=("headroom_bytes",)) as brk:
            client = db._BrokerClient(sock, "t5", "gap.degap:r2f5")
            with self.assertRaisesRegex(db.BrokerUnavailableError, "headroom_bytes"):
                client.run_supervised(
                    lambda cpu: [sys.executable, "-c", f"open({str(marker2)!r}, 'w').write('bad')"],
                    attempt="directbridge.no_headroom",
                    stage="minimap2",
                    desired_cpu=1,
                    peak_bytes=gib,
                    scratch_bytes=1024 * 1024,
                    stdout_path=self.root / "f5_2.out",
                )
            self.assertFalse(marker2.exists(), "Command must never run on grant missing headroom_bytes")
            self.assertEqual(len(brk.active_leases), 0, "Rejected grant reservation must be retired cleanly")

    def test_r2_finding6_shared_scratch_serializes_concurrent_libraries_without_enospc(self):
        """R2 Finding 6: 3 MiB free scratch with two 2 MiB HiFi/ONT waves must serialize cleanly without ENOSPC."""
        rng = random.Random(20261220)
        wL, wR = _dna(rng, 4200), _dna(rng, 4200)
        wings = {"g1": (wL, wR)}
        hf_fa = self.root / "hf_cap.fa"
        ont_fa = self.root / "ont_cap.fa"
        # Use non-hitting reads so each library runs one 2-output Pass 1 wave (2 * 1 MiB = 2 MiB estimated each).
        hf_fa.write_text(f">h1\n{_dna(rng, 3000)}\n")
        ont_fa.write_text(f">o1\n{_dna(rng, 3000)}\n")

        mib = 1024 * 1024
        cap_bytes = 3 * mib
        live_lock = threading.Lock()
        live_files = {}  # path -> virtual size (1 MiB per PAF output)
        peak_live = 0
        real_standalone = db._run_standalone_process
        real_unlink = Path.unlink

        def virtual_avail(_path):
            with live_lock:
                used = sum(live_files.values())
                return max(0, cap_bytes - used)

        def capacity_checked_standalone(cmd, *, stdout_path, stderr_path=None, cancel=None):
            nonlocal peak_live
            key = str(Path(stdout_path).resolve())
            with live_lock:
                if sum(live_files.values()) + mib > cap_bytes:
                    raise OSError(errno.ENOSPC, "Simulated 3 MiB scratch capacity exceeded!")
                live_files[key] = mib
                peak_live = max(peak_live, sum(live_files.values()))
            time.sleep(0.05)
            return real_standalone(cmd, stdout_path=stdout_path, stderr_path=stderr_path, cancel=cancel)

        def tracked_unlink(self_path, *args, **kwargs):
            key = str(self_path.resolve())
            with live_lock:
                live_files.pop(key, None)
            return real_unlink(self_path, *args, **kwargs)

        fresh_budget = db._ScratchBudget()
        with patch.object(db, "_SCRATCH_BUDGET", fresh_budget), patch.object(
            db, "_available_scratch_bytes", side_effect=virtual_avail
        ), patch.object(
            db, "_run_standalone_process", side_effect=capacity_checked_standalone
        ), patch.object(Path, "unlink", tracked_unlink):
            res = db.scan_libraries(
                [("hifi", hf_fa), ("ont", ont_fa)],
                wings,
                500,
                200000,
                4,
                self.root,
                parallel=True,
            )
        self.assertEqual(dict(res), {})
        self.assertLessEqual(peak_live, cap_bytes)
        self.assertEqual(sum(live_files.values()), 0)

    def test_r3_finding1_python_interpreter_launcher_declines_chunking(self):
        """R3 Finding 1: single-line `exec /abs/python3 /abs/site_mapper.py "$@"` must NOT pass transparency and must preserve Pass-2 qa,qb order."""
        rng = random.Random(20261221)
        real_mm2 = shutil.which("minimap2")
        self.assertIsNotNone(real_mm2)

        w0L, w0R = _dna(rng, 2300), _dna(rng, 2300)
        w1L, w1R = _dna(rng, 2300), _dna(rng, 2300)
        qa = w0L + _dna(rng, 400) + w0R
        qb = w1L + _dna(rng, 400) + w1R
        pool = self.root / "r3_py_launch_pool.fa"
        pool.write_text(f">qb\n{qb}\n>qa\n{qa}\n")
        self.assertLess(pool.stat().st_size, 50_000)
        wings = {"g0": (w0L, w0R), "g1": (w1L, w1R)}

        # Dispatcher injects -I 1 -K 1 ONLY for CIGAR jobs with non-empty queries (so empty 0-query probe stays single-part!).
        site_mapper = self.root / "site_mapper.py"
        site_mapper.write_text(
            "import os, sys\n"
            f"mm2 = {str(real_mm2)!r}\n"
            "args = sys.argv[1:]\n"
            "qpath = args[-1] if args else ''\n"
            "qsize = os.path.getsize(qpath) if qpath and os.path.exists(qpath) else 0\n"
            "if '-c' in args and qsize > 0:\n"
            "    os.execvp(mm2, [mm2, '-I', '1', '-K', '1', *args])\n"
            "os.execvp(mm2, [mm2, *args])\n"
        )
        wrap_dir = self.root / "wrap_py_launcher"
        wrap_dir.mkdir()
        wrapper = wrap_dir / "minimap2"
        wrapper.write_text(f"#!/bin/sh\nexec {sys.executable} {site_mapper} \"$@\"\n")
        os.chmod(wrapper, 0o755)

        # Positive & negative transparency assertions
        self.assertTrue(db._is_transparent_minimap2_exe(real_mm2))
        self.assertFalse(db._is_transparent_minimap2_exe(sys.executable))
        self.assertFalse(db._is_transparent_minimap2_exe(str(wrapper)))

        # Benign static-flag shim still qualifies
        benign = self.root / "minimap2_static_shim"
        benign.write_text(f"#!/bin/sh\nexec {real_mm2} -f 0.0002 \"$@\"\n")
        os.chmod(benign, 0o755)
        self.assertTrue(db._is_transparent_minimap2_exe(str(benign)))

        launch_path = str(wrap_dir) + os.pathsep + os.environ.get("PATH", "")
        with patch.dict(os.environ, {"PATH": launch_path}, clear=False):
            ser_pafs = {}
            ser_found = db.scan(pool, wings, "external", 500, 200000, 1, self.root, parallel=False, paf_out=ser_pafs)
            self.assertEqual([l.split("\t")[0] for l in ser_pafs["screen_L.paf"].decode().splitlines()], ["qb", "qa"])
            self.assertEqual([l.split("\t")[0] for l in ser_pafs["align_asm20_L.paf"].decode().splitlines()], ["qa", "qb"])
            self.assertEqual([l.split("\t")[0] for l in ser_pafs["align_asm20_R.paf"].decode().splitlines()], ["qa", "qb"])

            par_pafs = {}
            with patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000):
                par_found = db.scan(pool, wings, "external", 500, 200000, 4, self.root, parallel=True, paf_out=par_pafs)
            self.assertEqual(par_pafs, ser_pafs)
            self.assertEqual(dict(par_found), dict(ser_found))

    def test_r4_frag_yes_shim_declines_chunking_and_matches_base_oracle(self):
        """R4 Blocking fix: static `--frag=yes` shim must be rejected by strict allowlist, preserving PAFs, winner set, and v2 plan vs base 6443902b."""
        rng = random.Random(20261223)
        real_mm2 = shutil.which("minimap2")
        self.assertIsNotNone(real_mm2)

        wL = _dna(rng, 3000)
        ins = _dna(rng, 140)
        wR = _dna(rng, 3200)
        donor = wL + ins + wR
        pool = self.root / "r4_frag_pair.fa"
        pool.write_text(f">pair/1\n{donor}\n>pair/2\n{db.rc(donor)}\n")
        self.assertLess(pool.stat().st_size, 50_000)
        wings = {"g": (wL, wR)}

        wrap_dir = self.root / "wrap_frag_yes"
        wrap_dir.mkdir()
        wrapper = wrap_dir / "minimap2"
        wrapper.write_text(f"#!/bin/sh\nexec {real_mm2} --frag=yes \"$@\"\n")
        os.chmod(wrapper, 0o755)

        # Strict allowlist checks: ONLY empty or -f <num> / -f<num> pass; --frag=yes and all other flags fail.
        self.assertTrue(db._is_safe_static_mm2_args([]))
        self.assertTrue(db._is_safe_static_mm2_args(["-f", "0.0002"]))
        self.assertTrue(db._is_safe_static_mm2_args(["-f0.0002"]))
        self.assertTrue(db._is_safe_static_mm2_args(["-f", "1000"]))
        self.assertFalse(db._is_safe_static_mm2_args(["--frag=yes"]))
        self.assertFalse(db._is_safe_static_mm2_args(["--secondary=no"]))
        self.assertFalse(db._is_safe_static_mm2_args(["-k", "15"]))
        self.assertFalse(db._is_safe_static_mm2_args(["-f"]))
        self.assertFalse(db._is_transparent_minimap2_exe(str(wrapper)))

        base_db = _load_base_direct_bridge()
        self.assertIsNotNone(base_db)

        frag_path = str(wrap_dir) + os.pathsep + os.environ.get("PATH", "")
        with patch.dict(os.environ, {"PATH": frag_path}, clear=False):
            ser_pafs = {}
            ser_found = db.scan(pool, wings, "external", 500, 200000, 1, self.root, parallel=False, paf_out=ser_pafs)
            par_pafs = {}
            with patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000):
                par_found = db.scan(pool, wings, "external", 500, 200000, 4, self.root, parallel=True, paf_out=par_pafs)

            self.assertEqual(par_pafs, ser_pafs)
            self.assertEqual(dict(par_found), dict(ser_found))
            # Verify fragment-paired naming (/1/1, /2/2) actually triggered under --frag=yes in whole-query PAFs
            screen_qnames = {
                line.split("\t")[0]
                for side in ("screen_L.paf", "screen_R.paf")
                for line in ser_pafs[side].decode().splitlines()
                if line
            }
            self.assertTrue(any(q.endswith("/1/1") or q.endswith("/2/2") for q in screen_qnames), screen_qnames)

            base_dir = self.root / "r4_base"
            ser_dir = self.root / "r4_ser"
            par_dir = self.root / "r4_par"
            base_jobs = [self._write_job(base_dir, "g", wL, wR)]
            ser_jobs = [self._write_job(ser_dir, "g", wL, wR)]
            par_jobs = [self._write_job(par_dir, "g", wL, wR)]

            base_wins = base_db.batch_plan(base_jobs, pool, 500, 200000, 1, base_dir)
            with patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000):
                ser_wins = db.batch_plan(ser_jobs, pool, 500, 200000, 1, ser_dir, parallel=False)
                par_wins = db.batch_plan(par_jobs, pool, 500, 200000, 4, par_dir, parallel=True)

            self.assertEqual(base_wins, set())
            self.assertEqual(ser_wins, base_wins)
            self.assertEqual(par_wins, base_wins)

            base_plan = (base_dir / "g" / "bridge-input.json").read_text()
            ser_plan = (ser_dir / "g" / "bridge-input.json").read_text()
            par_plan = (par_dir / "g" / "bridge-input.json").read_text()
            self.assertEqual(ser_plan, base_plan)
            self.assertEqual(par_plan, base_plan)
            self.assertIsNone(json.loads(par_plan)["winner"])

    def test_r3_finding2_prepare_ready_group_and_dropped_grant_reply_reconciles(self):
        """R3 Finding 2: prepare + ready_group pre-binds gated leader at admission and reconciles dropped grant replies after verified exit."""
        sock = self.root / "r3_f2.sock"

        # 1) Happy path with prepare + ready_group
        ok_marker = self.root / "r3_f2_ok.flag"
        with _MockResourceBroker(sock, token="t2", grant_cpu=2, support_prepare=True) as brk:
            client = db._BrokerClient(sock, "t2", "gap.degap:r3f2")
            rc, grant = client.run_supervised(
                lambda cpu: [
                    sys.executable,
                    "-c",
                    f"import sys; open({str(ok_marker)!r}, 'w').write(sys.argv[1])",
                    str(cpu),
                ],
                attempt="directbridge.r3f2.ok",
                stage="minimap2",
                desired_cpu=2,
                peak_bytes=256 * 1024 * 1024,
                scratch_bytes=1024 * 1024,
                stdout_path=self.root / "r3f2_ok.out",
            )
            self.assertEqual(rc, 0)
            self.assertEqual(grant["cpu"], 2)
            self.assertEqual(ok_marker.read_text(), "2")
            self.assertEqual(len(brk.prepare_msgs), 1)
            self.assertEqual(len(brk.requests), 1)
            self.assertIn("ready_group", brk.requests[0])
            self.assertIn("prep_id", brk.requests[0])
            self.assertEqual(len(brk.active_leases), 0)
            self.assertEqual(len(brk.pending_preps), 0)

        # 2) Dropped grant reply AFTER real ledger admission: fail closed, marker absent, verified exit, 0 stranded leases
        drop_marker = self.root / "r3_f2_dropped.flag"
        with _MockResourceBroker(
            sock, token="t2", grant_cpu=2, support_prepare=True, drop_grant_reply_once=True
        ) as brk:
            client = db._BrokerClient(sock, "t2", "gap.degap:r3f2")
            with self.assertRaises(db.BrokerUnavailableError):
                client.run_supervised(
                    lambda cpu: [sys.executable, "-c", f"open({str(drop_marker)!r}, 'w').write('bad')"],
                    attempt="directbridge.r3f2.dropped",
                    stage="minimap2",
                    desired_cpu=2,
                    peak_bytes=256 * 1024 * 1024,
                    scratch_bytes=1024 * 1024,
                    stdout_path=self.root / "r3f2_drop.out",
                )
            self.assertFalse(drop_marker.exists(), "Payload must never execute when grant reply drops")
            self.assertEqual(len(brk.requests), 1)
            self.assertIn("ready_group", brk.requests[0])
            self.assertEqual(len(brk.active_leases), 0, "Dropped grant reply must reconcile to 0 active leases after verified exit")
            self.assertEqual(len(brk.pending_preps), 0)

    def test_r3_finding3_standalone_cancellation_controls_including_group_sigkill_and_term_resistant_descendant(self):
        """R3 Finding 3: driver-group SIGTERM, direct-driver SIGKILL, and driver-group SIGKILL all kill mapper + SIGTERM-resistant descendant."""
        import signal

        for mode in ("group_sigterm", "direct_sigkill", "group_sigkill"):
            with self.subTest(mode=mode):
                ready_flag = self.root / f"r3f3_ready_{mode}.pids"
                done_flag = self.root / f"r3f3_done_{mode}.flag"
                gc_stub = self.root / f"r3f3_gc_{mode}.py"
                gc_stub.write_text(
                    "import signal, time\n"
                    "signal.signal(signal.SIGTERM, signal.SIG_IGN)\n"
                    "time.sleep(2.5)\n"
                    f"open({str(done_flag)!r}, 'w').write('gc_survived')\n"
                )
                mapper_stub = self.root / f"r3f3_mapper_{mode}.py"
                mapper_stub.write_text(
                    "import os, subprocess, sys, time\n"
                    f"gc = subprocess.Popen([sys.executable, {str(gc_stub)!r}])\n"
                    f"open({str(ready_flag)!r}, 'w').write(f'{{os.getpid()}} {{gc.pid}}')\n"
                    "time.sleep(2.5)\n"
                    f"open({str(done_flag)!r}, 'w').write('mapper_survived')\n"
                )
                driver_script = self.root / f"r3f3_driver_{mode}.py"
                driver_script.write_text(
                    f"import sys\nsys.path.insert(0, {str(REPO_ROOT / 'bin')!r})\n"
                    "import DirectBridge as db\n"
                    f"db._run_standalone_process([sys.executable, {str(mapper_stub)!r}], stdout_path={str(self.root / f'r3f3_{mode}.paf')!r})\n"
                )

                driver = subprocess.Popen([sys.executable, str(driver_script)], start_new_session=True)
                mapper_pid = gc_pid = None
                try:
                    deadline = time.monotonic() + 5.0
                    while (not ready_flag.exists() or len(ready_flag.read_text().split()) < 2) and time.monotonic() < deadline:
                        time.sleep(0.02)
                    self.assertTrue(ready_flag.exists(), f"Mapper never reported ready ({mode})")
                    mapper_pid, gc_pid = map(int, ready_flag.read_text().split())
                    if mode == "group_sigterm":
                        os.killpg(driver.pid, signal.SIGTERM)
                    elif mode == "direct_sigkill":
                        os.kill(driver.pid, signal.SIGKILL)
                    else:
                        os.killpg(driver.pid, signal.SIGKILL)
                    driver.wait(timeout=5.0)

                    # Wait briefly for standalone guardian to drain mapper + TERM-resistant grandchild
                    end = time.monotonic() + 2.5
                    while time.monotonic() < end:
                        still_alive = []
                        for pid in (mapper_pid, gc_pid):
                            try:
                                os.kill(pid, 0)
                                still_alive.append(pid)
                            except ProcessLookupError:
                                pass
                        if not still_alive:
                            break
                        time.sleep(0.02)
                    self.assertEqual(still_alive, [], f"Processes survived {mode}: {still_alive}")
                    time.sleep(0.25)
                    self.assertFalse(done_flag.exists(), f"Delayed marker written after {mode}!")
                finally:
                    if driver.poll() is None:
                        try:
                            os.killpg(driver.pid, signal.SIGKILL)
                        except ProcessLookupError:
                            pass
                        driver.wait(timeout=3.0)
                    for pid in (mapper_pid, gc_pid):
                        if pid:
                            try:
                                os.kill(pid, signal.SIGKILL)
                            except ProcessLookupError:
                                pass

    def test_r3_finding4_positive_hit_dual_fa_and_pass2_shared_scratch_matches_serial(self):
        """R3 Finding 4: 1 spanning 7 kb molecule per library under 4 MiB + 10,000 B free must serialize cleanly and match serial candidates."""
        rng = random.Random(20261222)
        wL, wR = _dna(rng, 3200), _dna(rng, 3200)
        ins_hf = _dna(rng, 600)
        ins_ont = _dna(rng, 600)
        wings = {"g1": (wL, wR)}
        hf_fa = self.root / "r3f4_hf.fa"
        ont_fa = self.root / "r3f4_ont.fa"
        hf_fa.write_text(f">hf_span\n{wL + ins_hf + wR}\n")
        ont_fa.write_text(f">ont_span\n{wL + ins_ont + wR}\n")
        self.assertLess(hf_fa.stat().st_size, 50_000)
        self.assertLess(ont_fa.stat().st_size, 50_000)

        ser_found = db.scan_libraries(
            [("hifi", hf_fa), ("ont", ont_fa)],
            wings,
            500,
            200000,
            1,
            self.root,
            parallel=False,
        )
        self.assertEqual(len(ser_found["g1"]), 2)

        mib = 1024 * 1024
        cap_bytes = 4 * mib + 10_000
        live_lock = threading.Lock()
        live_files = {}  # path -> modeled size (actual bytes for dual.fa, 1 MiB per PAF output)
        peak_live = 0
        real_standalone = db._run_standalone_process
        real_open = Path.open
        real_unlink = Path.unlink

        def virtual_avail(_path):
            with live_lock:
                return max(0, cap_bytes - sum(live_files.values()))

        def tracked_open(self_path, mode="r", *args, **kwargs):
            fh = real_open(self_path, mode, *args, **kwargs)
            if self_path.name == "dual.fa" and "w" in mode:
                orig_close = fh.close

                def _close_and_track():
                    nonlocal peak_live
                    orig_close()
                    sz = self_path.stat().st_size if self_path.exists() else 0
                    key = str(self_path.resolve())
                    with live_lock:
                        live_files[key] = sz
                        peak_live = max(peak_live, sum(live_files.values()))

                fh.close = _close_and_track
            return fh

        def capacity_checked_standalone(cmd, *, stdout_path, stderr_path=None, cancel=None):
            nonlocal peak_live
            key = str(Path(stdout_path).resolve())
            with live_lock:
                if sum(live_files.values()) + mib > cap_bytes:
                    raise OSError(errno.ENOSPC, "Simulated 4 MiB + 10,000 B scratch capacity exceeded!")
                live_files[key] = mib
                peak_live = max(peak_live, sum(live_files.values()))
            return real_standalone(cmd, stdout_path=stdout_path, stderr_path=stderr_path, cancel=cancel)

        def tracked_unlink(self_path, *args, **kwargs):
            key = str(self_path.resolve())
            with live_lock:
                live_files.pop(key, None)
            return real_unlink(self_path, *args, **kwargs)

        fresh_budget = db._ScratchBudget()
        with patch.object(db, "_SCRATCH_BUDGET", fresh_budget), patch.object(
            db, "_available_scratch_bytes", side_effect=virtual_avail
        ), patch.object(
            db, "_run_standalone_process", side_effect=capacity_checked_standalone
        ), patch.object(Path, "open", tracked_open), patch.object(Path, "unlink", tracked_unlink):
            par_found = db.scan_libraries(
                [("hifi", hf_fa), ("ont", ont_fa)],
                wings,
                500,
                200000,
                4,
                self.root,
                parallel=True,
            )
        self.assertEqual(dict(par_found), dict(ser_found))
        self.assertLessEqual(peak_live, cap_bytes)
        self.assertEqual(sum(live_files.values()), 0)

    def test_finding7_scratch_budget_and_uncapped_peak_ram_accounting(self):
        """Finding 7: peak RAM scales uncapped with target/query/CIGAR/CPU, stat errors fail closed, scratch is checked before staging."""
        t_fa = self.root / "t.fa"
        q_fa = self.root / "q.fa"
        t_fa.write_text(">t\nACGT\n")
        q_fa.write_text(">q\nACGT\n")

        # 1) Fail-closed on stat failure (never silently returns 0)
        with self.assertRaises(FileNotFoundError):
            db._estimate_minimap2_peak_bytes(self.root / "no_such_target.fa", q_fa, 4)

        # 2) Uncapped scaling above 4 GiB with synthetic metadata (no large local files!)
        def fake_stat(p):
            return 500 * 1024 * 1024 if Path(p) == t_fa else 200 * 1024 * 1024

        with patch.object(db, "_stat_file_bytes", side_effect=fake_stat):
            est_screen_1 = db._estimate_minimap2_peak_bytes(t_fa, q_fa, 1, extra_args=("--secondary=no",))
            est_cigar_8 = db._estimate_minimap2_peak_bytes(t_fa, q_fa, 8, extra_args=("--secondary=no", "-c", "--eqx"))
            self.assertGreater(est_screen_1, 6 * 1024**3, "Large target estimate must not saturate at 4 GiB")
            self.assertGreater(est_cigar_8, est_screen_1, "CIGAR + higher CPU must raise memory envelope")

        # 3) Insufficient scratch declines whole-record chunk staging BEFORE writing any chunk FASTAs
        multi_fa = self.root / "multi_scratch.fa"
        multi_fa.write_text(">r0\n" + "ACGT" * 600 + "\n>r1\n" + "TGCA" * 600 + "\n")
        with patch.object(db, "_available_scratch_bytes", return_value=1024):
            plan = db._plan_whole_record_chunks_from_fasta(
                multi_fa, max_chunks=2, min_bases=1000, tmp_dir=self.root, prefix="nospc"
            )
            self.assertIsNone(plan)
            self.assertEqual(list(self.root.glob("nospc_c*.fa")), [])

        # 4) Insufficient scratch in _run_minimap2_wave fails closed with ENOSPC before launching
        with patch.object(db, "_available_scratch_bytes", return_value=1024), patch.object(
            db.subprocess, "Popen", side_effect=AssertionError("must not spawn when scratch is insufficient")
        ):
            with self.assertRaises(OSError) as ctx_spc:
                db._run_minimap2_wave(
                    [("w1", t_fa, q_fa, self.root / "out.paf", "asm20", ())],
                    2,
                    parallel=True,
                )
            self.assertEqual(ctx_spc.exception.errno, errno.ENOSPC)

        # 5) Broker requests report strictly nonzero scratch_bytes
        sock = self.root / "f7_broker.sock"
        with _MockResourceBroker(sock, token="t7", grant_cpu=1) as brk:
            with patch.dict(
                os.environ,
                {"CGAT_RESOURCE_BROKER": str(sock), "CGAT_RESOURCE_TOKEN": "t7", "CGAT_RESOURCE_SCOPE": "gap.degap:f7"},
                clear=False,
            ):
                db._run_minimap2_wave(
                    [("f7_job", t_fa, q_fa, self.root / "f7.paf", "asm20", ("--secondary=no",))],
                    1,
                    parallel=False,
                )
            self.assertEqual(len(brk.requests), 1)
            self.assertGreaterEqual(brk.requests[0]["scratch_bytes"], 1024 * 1024)

    def test_ont_second_preset_asm20_recovers_hit_missed_by_map_ont(self):
        """Retest gap: positive case actually REQUIRING ONT Pass 2 asm20 (map-ont fails on divergent paralog)."""
        base_db = _load_base_direct_bridge()
        rng = random.Random(77)

        def mutate(s, rate):
            out = list(s)
            for i in range(len(out)):
                if rng.random() < rate:
                    out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
            return "".join(out)

        wL = _dna(rng, 5500)
        core_R = _dna(rng, 4800)
        ext_R = _dna(rng, 4500)
        wR_true = core_R
        wR_paralog = mutate(core_R + ext_R, 0.11)
        read = wL + _dna(rng, 1000) + core_R + ext_R

        pool = self.root / "ont_asm20_only.fa"
        pool.write_text(f">r1\n{read}\n")
        self.assertLess(pool.stat().st_size, 50_000)
        wings = {"g_true": (wL, wR_true), "g_para": (_dna(rng, 5500), wR_paralog)}

        ser_pafs = {}
        ser_found = db.scan(pool, wings, "ont", 500, 200000, 1, self.root, parallel=False, paf_out=ser_pafs)
        par_pafs = {}
        par_found = db.scan(pool, wings, "ont", 500, 200000, 4, self.root, parallel=True, paf_out=par_pafs)

        # Prove map-ont_R produced ZERO accepted anchors while asm20_R recovered g_true at MAPQ 60!
        ont_acc = [
            db.project(l.split("\t"), read, wR_true if l.split("\t")[5] == "w1R" else wR_paralog, "R", 500, "ont")
            for l in ser_pafs["align_map-ont_R.paf"].decode().splitlines()
        ]
        asm_acc = [
            db.project(l.split("\t"), read, wR_true if l.split("\t")[5] == "w1R" else wR_paralog, "R", 500, "ont")
            for l in ser_pafs["align_asm20_R.paf"].decode().splitlines()
        ]
        self.assertFalse(any(ont_acc), "map-ont should fail to produce a qualifying R anchor on this fixture")
        self.assertTrue(any(asm_acc), "asm20 must rescue the qualifying R anchor")
        self.assertEqual(len(ser_found["g_true"]), 1)
        self.assertEqual(par_pafs, ser_pafs)
        self.assertEqual(dict(par_found), dict(ser_found))
        if base_db is not None:
            base_found = base_db.scan(pool, wings, "ont", 500, 200000, 1, self.root)
            self.assertEqual(dict(par_found), dict(base_found))

    def test_external_many_bins_interleaved_sides_exact_paf_and_candidates(self):
        rng = random.Random(12029)
        left, right = _dna(rng, 2100), _dna(rng, 2100)
        wings = {"g": (left, right)}
        pool = self.root / "many.fa"
        pool.write_text("".join(f">q{i}\n{left}{_dna(rng, 100 + i * 30)}{right}\n" for i in range(10)))
        self.assertLess(pool.stat().st_size, 50_000)
        expected, actual, serial_alts, parallel_alts = {}, {}, {}, {}
        serial = db.scan(pool, wings, "external", 500, 200000, 1, self.root,
                         parallel=False, paf_out=expected, alternatives=serial_alts)
        self.assertTrue(serial["g"])
        self.assertIn(b"cg:Z:", expected["align_asm20_L.paf"])
        waves = []
        run_wave = db._run_minimap2_wave

        def track(jobs, *args, **kwargs):
            waves.append([job[0] for job in jobs])
            return run_wave(jobs, *args, **kwargs)

        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000), \
             patch.object(db, "_available_memory_bytes", return_value=10 * 1024**3), \
             patch.object(db, "_run_minimap2_wave", side_effect=track):
            parallel = db.scan(pool, wings, "external", 500, 200000, 72, self.root,
                               parallel=True, paf_out=actual, alternatives=parallel_alts)
        self.assertEqual(len(waves[0]), 10)
        self.assertEqual(waves[1], [f"directbridge.external.pass2.asm20.{side}.c{i}"
                                   for i in range(10) for side in ("L", "R")])
        self.assertEqual(actual, expected)
        self.assertEqual(dict(parallel), dict(serial))
        self.assertEqual(parallel_alts, serial_alts)

    def test_memory_headroom_respects_tighter_ancestor_and_unreadable_limit(self):
        files = {
            "/proc/meminfo": "MemAvailable: 12345678 kB\n",
            "/proc/self/cgroup": "0::/job/step\n",
            "/sys/fs/cgroup/memory.max": "max",
            "/sys/fs/cgroup/job/memory.max": "8000000000",
            "/sys/fs/cgroup/job/memory.current": "3000000000",
            "/sys/fs/cgroup/job/step/memory.max": "7000000000",
            "/sys/fs/cgroup/job/step/memory.current": "1000000000",
        }
        with patch.object(Path, "read_text", lambda path: files[str(path)]), \
             patch.object(Path, "is_file", lambda path: str(path) in files):
            self.assertEqual(db._available_memory_bytes(), 5000000000)
            files["/sys/fs/cgroup/job/memory.max"] = "unknown"
            self.assertEqual(db._available_memory_bytes(), 0)

    def test_memory_headroom_reclaims_clean_file_cache_and_handles_missing_cgroup(self):
        # Cgroup v2: clean unmapped inactive+active file cache is reclaimable; shmem/mapped/dirty are not.
        v2_files = {
            "/proc/meminfo": "MemAvailable: 200000000 kB\n",
            "/proc/self/cgroup": "0::/job\n",
            "/sys/fs/cgroup/job/memory.max": "128000000000",
            "/sys/fs/cgroup/job/memory.current": "124000000000",
            "/sys/fs/cgroup/job/memory.stat": (
                "anon 4000000000\n"
                "shmem 10000000000\n"
                "inactive_file 80000000000\n"
                "active_file 30000000000\n"
                "file_mapped 2000000000\n"
                "file_dirty 1000000000\n"
                "file_writeback 500000000\n"
            ),
        }
        with patch.object(Path, "read_text", lambda path: v2_files[str(path)]), \
             patch.object(Path, "is_file", lambda path: str(path) in v2_files):
            # Reclaimable = 80G + 30G - 2G - 1G - 0.5G = 106.5G; effective_used = 17.5G; free = 110.5G.
            self.assertEqual(db._available_memory_bytes(), 110_500_000_000)

        # Cgroup v1 co-mounted controller (cpu,memory) with total_inactive_file / total_active_file.
        v1_files = {
            "/proc/meminfo": "MemAvailable: 200000000 kB\n",
            "/proc/self/cgroup": "4:cpu,memory:/lsf/job1\n",
            "/sys/fs/cgroup/cpu,memory/memory.limit_in_bytes": "9223372036854771712",
            "/sys/fs/cgroup/cpu,memory/memory.usage_in_bytes": "100000000000",
            "/sys/fs/cgroup/cpu,memory/lsf/job1/memory.limit_in_bytes": "100000000000",
            "/sys/fs/cgroup/cpu,memory/lsf/job1/memory.usage_in_bytes": "95000000000",
            "/sys/fs/cgroup/cpu,memory/lsf/job1/memory.stat": (
                "total_inactive_file 60000000000\n"
                "total_active_file 20000000000\n"
                "total_mapped_file 5000000000\n"
                "total_dirty 0\n"
                "total_writeback 0\n"
            ),
        }
        with patch.object(Path, "read_text", lambda path: v1_files[str(path)]), \
             patch.object(Path, "is_file", lambda path: str(path) in v1_files):
            # Reclaimable = 75G; effective_used = 20G; free = 80G.
            self.assertEqual(db._available_memory_bytes(), 80_000_000_000)

        # Missing /proc/self/cgroup must preserve valid MemAvailable rather than forcing serial.
        def read_no_cgroup(path):
            if str(path) == "/proc/meminfo":
                return "MemAvailable: 65536000 kB\n"
            raise FileNotFoundError(str(path))

        with patch.object(Path, "read_text", read_no_cgroup):
            self.assertEqual(db._available_memory_bytes(), 65536000 * 1024)

    def test_reserve_chunk_workers_wakes_immediately_on_cancel(self):
        tiny = self.root / "tiny_cancel.fa"
        tiny.write_text(">q\nACGT\n")
        jobs = [(str(i), tiny, tiny, self.root / f"out{i}.paf", "asm20", ("-c", "--eqx")) for i in range(4)]
        cancel = db._CancelToken()
        with patch.object(db, "_available_memory_bytes", return_value=4 * 1024**3):
            _, held = db._reserve_chunk_workers(jobs, 8, None)
            try:
                err = []

                def waiter():
                    try:
                        db._reserve_chunk_workers(jobs, 8, cancel)
                    except BaseException as exc:
                        err.append(exc)

                t = threading.Thread(target=waiter)
                t.start()
                time.sleep(0.02)
                cancel.cancel()
                t.join(timeout=2.0)
                self.assertFalse(t.is_alive())
                self.assertEqual(len(err), 1)
                self.assertIsInstance(err[0], db._CancelledError)
            finally:
                db._release_chunk_workers(held)
            self.assertEqual(db._chunk_ram_reserved, 0)

    def test_chunk_worker_cpu_memory_limits_and_failure_release(self):
        tiny = self.root / "tiny.fa"
        tiny.write_text(">q\nACGT\n")
        jobs = [(str(i), tiny, tiny, self.root / f"out{i}.paf", "asm20", ("-c", "--eqx")) for i in range(72)]
        # Tiny inputs fit 36 threads inside the 4 GiB worker floor. Without
        # telemetry, preserve serial progress without speculative extra threads.
        for gib, workers, cpu in ((200, 36, 2), (10, 2, 36), (0, 1, 1)):
            with self.subTest(gib=gib), patch.object(db, "_available_memory_bytes", return_value=gib * 1024**3), \
                 patch.object(db, "ThreadPoolExecutor", wraps=db.ThreadPoolExecutor) as executor, \
                 patch.object(db, "_run_minimap2_job") as mapper:
                db._run_minimap2_wave(jobs, 72, is_chunked=True)
                executor.assert_called_once_with(max_workers=workers)
                self.assertEqual([call.args[1] for call in mapper.call_args_list], [cpu] * len(jobs))
                self.assertEqual(db._chunk_ram_reserved, 0)
        with patch.object(db, "_run_minimap2_job", side_effect=RuntimeError("failed")):
            with self.assertRaisesRegex(RuntimeError, "failed"):
                db._run_minimap2_wave(jobs[:3], 8, is_chunked=True)
            self.assertEqual(db._chunk_ram_reserved, 0)

    def test_side_concurrent_and_chunked_scan_byte_identical_pafs_external(self):
        """Compete multiple gaps, uneven contig sizes, reverse strand, ties, and tandem alternatives (<50 KB)."""
        rng = random.Random(20261207)
        g1_L, g1_R = _dna(rng, 4200), _dna(rng, 4200)
        g1_ins = _dna(rng, 900)
        g2_L, g2_R = _dna(rng, 4200), _dna(rng, 4200)
        g2_ins = _dna(rng, 800)
        g3_core = _dna(rng, 4200) + "C"
        g3_L = g3_core + "TA" * 1600
        g3_R = "G" + _dna(rng, 4200)
        g3_alt_mol = g3_core + "TA" * 200 + _dna(rng, 700) + g3_R
        g4_L, g4_R = _dna(rng, 4000), _dna(rng, 4000)

        baseline = self.root / "baseline.fa"
        baseline.write_text(
            f">chr1\n{g1_L}{'N'*100}{g1_R}\n"
            f">chr2\n{g2_L}{'N'*100}{g2_R}\n"
            f">chr3\n{g3_L}{'N'*100}{g3_R}\n"
            f">chr4\n{g4_L}{'N'*100}{g4_R}\n"
        )

        # Total pool strictly < 50 KB with uneven sizes, wrapped FASTA, header comments, and no trailing newline.
        records = [
            ("giant_shared_a", g1_L + g1_ins + g1_R + _dna(rng, 800) + g2_L + g2_ins + g2_R),
            ("small_decoy_0", _dna(rng, 800)),
            ("rev_g2_donor", db.rc(g2_L + g2_ins + g2_R)),
            ("tie_g1_b", g1_L + g1_ins + g1_R),
            ("tandem_alt_mol", g3_alt_mol),
            ("small_decoy_1", _dna(rng, 700)),
        ]
        pool = self.root / "bridge_contigs.fa"
        pool.write_text("\n".join(f">{name} len={len(seq)}\n{_wrap_fasta(seq, 70)}" for name, seq in records))
        self.assertLess(pool.stat().st_size, 50_000)

        wings = {"g1": (g1_L, g1_R), "g2": (g2_L, g2_R), "g3": (g3_L, g3_R), "g4": (g4_L, g4_R)}

        serial_pafs, serial_alts = {}, {}
        serial_found = db.scan(
            pool, wings, "external", 500, 200000, 1, self.root,
            baseline=baseline, alternatives=serial_alts, parallel=False, paf_out=serial_pafs,
        )

        side_pafs, side_alts = {}, {}
        side_found = db.scan(
            pool, wings, "external", 500, 200000, 4, self.root,
            baseline=baseline, alternatives=side_alts, parallel=True, paf_out=side_pafs,
        )
        self.assertEqual(side_pafs, serial_pafs)
        self.assertEqual(dict(side_found), dict(serial_found))
        self.assertEqual(side_alts, serial_alts)

        chunk_pafs, chunk_alts = {}, {}
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 5000):
            chunk_found = db.scan(
                pool, wings, "external", 500, 200000, 6, self.root,
                baseline=baseline, alternatives=chunk_alts, parallel=True, paf_out=chunk_pafs,
            )
        self.assertEqual(chunk_pafs, serial_pafs)
        self.assertEqual(dict(chunk_found), dict(serial_found))
        self.assertEqual(chunk_alts, serial_alts)

        # Full batch_plan comparison vs base 6443902b oracle + plan_winner offset replay
        base_db = _load_base_direct_bridge()
        base_dir = self.root / "plan_base"
        par_dir = self.root / "plan_parallel"
        base_jobs = [self._write_job(base_dir, g, *pair) for g, pair in wings.items()]
        par_jobs = [self._write_job(par_dir, g, *pair) for g, pair in wings.items()]

        base_wins = base_db.batch_plan(base_jobs, pool, 500, 200000, 1, base_dir, baseline=baseline)
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 5000):
            par_wins = db.batch_plan(par_jobs, pool, 500, 200000, 6, par_dir, baseline=baseline, parallel=True)
        self.assertEqual(par_wins, base_wins)
        self.assertEqual(base_wins, {"g1", "g2"})

        for g, pair in wings.items():
            self.assertEqual(
                (par_dir / g / "bridge-input.json").read_text(),
                (base_dir / g / "bridge-input.json").read_text(),
                f"bridge-input.json mismatch vs base 6443902b for {g}",
            )
            parsed = json.loads((par_dir / g / "bridge-input.json").read_text())
            if g in base_wins:
                self.assertIsNotNone(db.plan_winner(parsed, pair, 500, 200000))
            else:
                self.assertIsNone(db.plan_winner(parsed, pair, 500, 200000))

    def test_dual_side_pass2b_one_side_strong_hor_rescue_under_50kb_and_repeated_wings(self):
        """Force both align_10k_L.paf and align_10k_R.paf in a strictly <50 KB real-minimap2 fixture + repeated wings control."""
        rng = random.Random(42)
        inner1, dupR, extraR = _dna(rng, 5000), _dna(rng, 5800), _dna(rng, 5500)
        L1, R1 = _dna(rng, 5200), inner1 + dupR
        L2, R2 = _dna(rng, 5200), dupR + extraR
        read_g1 = L1 + _dna(rng, 500) + inner1 + dupR + extraR

        inner3, dupL, extraL = _dna(rng, 5000), _dna(rng, 5800), _dna(rng, 5500)
        L3, R3 = dupL + inner3, _dna(rng, 5200)
        L4, R4 = extraL + dupL, _dna(rng, 5200)
        read_g3 = extraL + dupL + inner3 + _dna(rng, 500) + R3

        pool = self.root / "hor_under_50kb.fa"
        pool.write_text(f">r1\n{read_g1}\n>r3\n{read_g3}\n")
        self.assertLess(pool.stat().st_size, 50_000)

        wings = {"g1": (L1, R1), "g2": (L2, R2), "g3": (L3, R3), "g4": (L4, R4)}
        ser_pafs = {}
        ser_found = db.scan(pool, wings, "ont", 200, 200000, 1, self.root, parallel=False, paf_out=ser_pafs)
        self.assertIn("align_10k_L.paf", ser_pafs)
        self.assertIn("align_10k_R.paf", ser_pafs)
        self.assertEqual((len(ser_found["g1"]), len(ser_found["g3"])), (1, 1))

        par_pafs = {}
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 5000), patch.object(
            db, "QUERY_CHUNK_READ_MIN_MEAN_BP", 1000
        ):
            par_found = db.scan(pool, wings, "ont", 200, 200000, 4, self.root, parallel=True, paf_out=par_pafs)
        self.assertEqual(par_pafs, ser_pafs)
        self.assertEqual(dict(par_found), dict(ser_found))

        # Separate <35 KB repeated identical wings tie-breaking control
        rep_L, rep_R = _dna(rng, 4500), _dna(rng, 4500)
        rep_pool = self.root / "rep_wings.fa"
        rep_pool.write_text(
            f">m1\n{rep_L + _dna(rng, 900) + rep_R}\n>m2\n{db.rc(rep_L + _dna(rng, 900) + rep_R)}\n"
        )
        self.assertLess(rep_pool.stat().st_size, 50_000)
        rep_wings = {"g5": (rep_L, rep_R), "g6": (rep_L, rep_R)}
        rp_ser, rp_par = {}, {}
        rf_ser = db.scan(rep_pool, rep_wings, "ont", 500, 200000, 1, self.root, parallel=False, paf_out=rp_ser)
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 5000), patch.object(
            db, "QUERY_CHUNK_READ_MIN_MEAN_BP", 1000
        ):
            rf_par = db.scan(rep_pool, rep_wings, "ont", 500, 200000, 4, self.root, parallel=True, paf_out=rp_par)
        self.assertEqual(rp_par, rp_ser)
        self.assertEqual(dict(rf_par), dict(rf_ser))

    @unittest.skipUnless(shutil.which("nucmer"), "nucmer required for end-to-end FamilyGap verification")
    def test_end_to_end_base_oracle_external_read_polish_and_negative_evidence(self):
        """Retest gap: verify end-to-end equivalence vs base 6443902b through polished sequence, evidence, and final edited sequence."""
        base_db = _load_base_direct_bridge()
        self.assertIsNotNone(base_db)

        rng = random.Random(20261218)
        g_ext_L, g_ext_R = _dna(rng, 4600), _dna(rng, 4600)
        g_ext_ins = _dna(rng, 1100)
        g_rd_L, g_rd_R = _dna(rng, 4600), _dna(rng, 4600)
        g_rd_ins = _dna(rng, 1400)
        g_neg_L, g_neg_R = _dna(rng, 4600), _dna(rng, 4600)

        baseline = self.root / "e2e_base.fa"
        prefix = "C" * 40
        baseline.write_text(
            f">chr1\n{prefix}{g_rd_L}{'N' * 100}{g_rd_R}\n"
            f">chr2\n{g_ext_L}{'N' * 100}{g_ext_R}\n"
            f">chr3\n{g_neg_L}{'N' * 100}{g_neg_R}\n"
        )
        ext_pool = self.root / "ext.fa"
        ext_pool.write_text(f">ext_donor\n{db.rc(g_ext_L + g_ext_ins + g_ext_R)}\n")
        self.assertLess(ext_pool.stat().st_size, 50_000)

        preproc = self.root / "e2e_preproc"
        pr_dir = preproc / "processed_reads"
        pr_dir.mkdir(parents=True)
        noisy = list(g_rd_ins)
        for pos in (200, 700, 1100):
            noisy[pos] = "G" if noisy[pos] != "G" else "C"
        ont_fa = pr_dir / "ont_reads.fa"
        hifi_fa = pr_dir / "hifi_reads.fa"
        ont_fa.write_text(f">ont_span\n{g_rd_L + ''.join(noisy) + g_rd_R}\n")
        hifi_fa.write_text(
            "".join(f">hf_pol_{i}\n{g_rd_L[-700:] + g_rd_ins + g_rd_R[:700]}\n" for i in range(3))
        )
        self.assertLess(ont_fa.stat().st_size, 50_000)
        self.assertLess(hifi_fa.stat().st_size, 50_000)

        g_rd_info = {"start": len(prefix) + len(g_rd_L) + 1, "end": len(prefix) + len(g_rd_L) + 100}

        def run_pipeline(mod, tag, *, threads, parallel_flag=None):
            work = self.root / f"e2e_{tag}"
            jobs = [
                self._write_job(work, "g_ext", g_ext_L, g_ext_R),
                self._write_job(
                    work,
                    "g_rd",
                    g_rd_L,
                    g_rd_R,
                    extra={"chromosome": "chr1", "gap_info": g_rd_info, "certify_locus": True},
                ),
                self._write_job(work, "g_neg", g_neg_L, g_neg_R),
            ]
            for j in jobs:
                (Path(j["job_dir"]) / "processed_reads").symlink_to(pr_dir.resolve())
            bp_kwargs = {"baseline": baseline}
            brp_kwargs = {"baseline": baseline}
            if parallel_flag is not None:
                bp_kwargs["parallel"] = parallel_flag
                brp_kwargs["parallel"] = parallel_flag
            ext_wins = mod.batch_plan(jobs, ext_pool, 500, 200000, threads, work, **bp_kwargs)
            mod.batch_read_plan(jobs, preproc, 500, 200000, threads, work, skip_gaps=ext_wins, **brp_kwargs)

            def no_ext(family, path):
                for sub in ("assembly", "reads"):
                    (path / sub).mkdir(parents=True, exist_ok=True)
                atomic_json(path / "reads" / "stage.json", dict(files={}))
                atomic_json(path / "assembly" / "stage.json", dict(state=dict(stop_reason="no_extension_contigs")))
                return AttemptResult(stop_reason="no_extension_contigs")

            outcomes = {}
            consumer_calls = {"plan_winner": 0, "read_bridge": 0}
            orig_pw = mod.plan_winner
            orig_rb = mod.read_bridge

            def spy_pw(*a, **kw):
                consumer_calls["plan_winner"] += 1
                return orig_pw(*a, **kw)

            def spy_rb(*a, **kw):
                consumer_calls["read_bridge"] += 1
                return orig_rb(*a, **kw)

            for j in jobs:
                g = j["job_name"]
                jdir = Path(j["job_dir"])
                base_cfg = SimpleNamespace(
                    out=str(jdir),
                    seqleft=str(jdir / "seqleft.fasta"),
                    seqright=str(jdir / "seqright.fasta"),
                    edge=500,
                    thread=1,
                    data_type="ont",
                    MaximumExtensionRound=2,
                    MaximunExtensionLength=200000,
                    bridge_plan=str(jdir / "bridge-input.json"),
                    read_bridge_plan=str(jdir / "read-bridge-plan.json"),
                    tandem_baseline=str(baseline),
                    chromosome="chr1" if g == "g_rd" else None,
                    gap_span0=[g_rd_info["start"] - 1, g_rd_info["end"]] if g == "g_rd" else None,
                    certify_locus=(g == "g_rd"),
                    reads_info={"working_ont": str(ont_fa.resolve()), "working_hifi": str(hifi_fa.resolve())},
                )
                context = {
                    "files": {str(baseline.resolve()): content_hash(baseline)},
                    "code": {},
                    "tools": {},
                }
                # Explicitly bind sys.modules["DirectBridge"] to `mod` so FamilyGap.run_gap's
                # dynamic import genuinely executes `base_db` in the base arm and `db` in HEAD!
                with patch.dict(sys.modules, {"DirectBridge": mod}), patch.object(
                    mod, "plan_winner", side_effect=spy_pw
                ), patch.object(mod, "read_bridge", side_effect=spy_rb), patch(
                    "FamilyGap.prepare_context", return_value=context
                ), patch(
                    "FamilyGap.SingleRound", return_value=no_ext
                ):
                    res = run_gap(base_cfg).result
                outcomes[g] = {
                    "bridge_input": json.loads((jdir / "bridge-input.json").read_text()),
                    "read_plan": json.loads((jdir / "read-bridge-plan.json").read_text()),
                    "status": res["status"],
                    "bridge_method": res.get("bridge_method"),
                    "bridge": res.get("bridge"),
                    "final_seq": next(db.fasta(jdir / res["final_sequence"]))[1] if res.get("final_sequence") else None,
                    "insert_seq": (
                        next(db.fasta(jdir / res["integration_sequence"]))[1]
                        if res.get("integration_sequence")
                        else None
                    ),
                }
            return ext_wins, outcomes, consumer_calls

        base_wins, base_out, base_calls = run_pipeline(base_db, "base", threads=1)
        par_wins, par_out, par_calls = run_pipeline(db, "par", threads=4, parallel_flag=True)

        self.assertGreater(base_calls["plan_winner"], 0, "Base arm must invoke base_db.plan_winner")
        self.assertGreater(base_calls["read_bridge"], 0, "Base arm must invoke base_db.read_bridge")
        self.assertEqual(par_calls, base_calls)

        self.assertEqual(par_wins, base_wins)
        self.assertEqual(par_wins, {"g_ext"})
        for outcome in base_out.values():
            for platform, path in [('hifi',hifi_fa), ('ont',ont_fa)]:
                outcome['read_plan']['pools'][platform]['sha256'] = content_hash(path)
        self.assertEqual(par_out, base_out)
        self.assertEqual(par_out["g_ext"]["status"], "closed")
        self.assertEqual(par_out["g_ext"]["insert_seq"], g_ext_ins)
        self.assertEqual(par_out["g_rd"]["status"], "closed")
        self.assertEqual(par_out["g_rd"]["insert_seq"], g_rd_ins)
        self.assertEqual(par_out["g_rd"]["final_seq"], g_rd_L + g_rd_ins + g_rd_R)
        self.assertNotEqual(par_out["g_neg"]["status"], "closed")

    def test_duplicate_molecule_id_error_all_paths(self):
        """Zero-hit pools return fast without full pool re-scan; duplicate candidate hit IDs fail closed."""
        rng = random.Random(20261210)
        wL, wR = _dna(rng, 4200), _dna(rng, 4200)
        wings = {"g1": (wL, wR)}

        no_hit_dup = self.root / "dup_nohit.fa"
        no_hit_dup.write_text(f">dup\n{_dna(rng, 3000)}\n>other\n{_dna(rng, 3000)}\n>dup\n{_dna(rng, 3000)}\n")
        # Empty wings returns immediately without scanning pool.
        with patch.object(db, "located_fasta", side_effect=AssertionError("must not scan pool when wings empty")):
            self.assertEqual(dict(db.scan(no_hit_dup, {}, "external", 500, 200000, 4, self.root, parallel=True)), {})
        # Zero-hit Pass 1 returns immediately without streaming the full read pool.
        for par, min_b in ((False, 2_000_000), (True, 2_000_000), (True, 1000)):
            with patch.object(db, "QUERY_CHUNK_MIN_BASES", min_b), patch.object(
                db, "located_fasta", side_effect=AssertionError("must not scan pool on zero-hit")
            ):
                res = db.scan(no_hit_dup, wings, "external", 500, 200000, 4, self.root, parallel=par)
                self.assertEqual(dict(res), {})

        hit_dup = self.root / "dup_hit.fa"
        hit_dup.write_text(f">span\n{wL + _dna(rng, 1000) + wR}\n>span\n{wL + _dna(rng, 1000) + wR}\n")
        for par, min_b in ((False, 2_000_000), (True, 1000)):
            with patch.object(db, "QUERY_CHUNK_MIN_BASES", min_b):
                with self.assertRaisesRegex(ValueError, "Duplicate bridge molecule ID: span"):
                    db.scan(hit_dup, wings, "external", 500, 200000, 4, self.root, parallel=par)

    def test_fai_enables_single_pass_whole_record_chunking_with_exact_lpt_parity(self):
        """Fresh .fai index plans whole-record LPT chunks with a single FASTA read pass."""
        rng = random.Random(20261219)
        multi_fa = self.root / "fai_multi.fa"
        seqs = {f"r{i}": _dna(rng, n) for i, n in enumerate([6000, 1000, 5000, 2000, 4000, 1500])}
        multi_fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        no_fai_dir = self.root / "chunks_nofai"
        fai_dir = self.root / "chunks_fai"
        no_fai_dir.mkdir()
        fai_dir.mkdir()
        plan_nofai = db._plan_whole_record_chunks_from_fasta(
            multi_fa, max_chunks=3, min_bases=1000, tmp_dir=no_fai_dir, prefix="m",
            scratch_budget=db._ScratchBudget(),
        )
        self.assertIsNotNone(plan_nofai)

        # Write matching .fai (NAME, LENGTH, OFFSET, LINEBASES, LINEWIDTH)
        fai_lines = []
        offset = 0
        for name, seq in seqs.items():
            hdr_len = len(name) + 2
            fai_lines.append(f"{name}\t{len(seq)}\t{offset + hdr_len}\t{len(seq)}\t{len(seq) + 1}\n")
            offset += hdr_len + len(seq) + 1
        fai_path = Path(str(multi_fa) + ".fai")
        fai_path.write_text("".join(fai_lines))

        real_open = Path.open
        fa_opens = 0

        def counting_open(self_path, *args, **kwargs):
            nonlocal fa_opens
            if self_path == multi_fa:
                fa_opens += 1
            return real_open(self_path, *args, **kwargs)

        with patch.object(Path, "open", counting_open):
            plan_fai = db._plan_whole_record_chunks_from_fasta(
                multi_fa, max_chunks=3, min_bases=1000, tmp_dir=fai_dir, prefix="m",
                scratch_budget=db._ScratchBudget(),
            )
        self.assertIsNotNone(plan_fai)
        self.assertEqual(fa_opens, 1)
        self.assertEqual(plan_fai["name_to_ordinal"], plan_nofai["name_to_ordinal"])
        self.assertEqual(
            [p.read_bytes() for p in plan_fai["chunk_paths"]],
            [p.read_bytes() for p in plan_nofai["chunk_paths"]],
        )

    def test_wrong_fai_swapped_names_and_wrong_lengths_fall_back_cleanly(self):
        """Finding #6: Swapped-name or wrong-length .fai falls back to exact LPT bins and ordinal order."""
        rng = random.Random(20261221)
        # Multiline CRLF FASTA ordered a (5000), b (3000), c (2000) -> LPT into 2 bins: [a] vs [b, c]
        seqs = {"a": _dna(rng, 5000), "b": _dna(rng, 3000), "c": _dna(rng, 2000)}
        fa = self.root / "crlf_abc.fa"
        raw_parts = []
        for name, seq in seqs.items():
            raw_parts.append(f">{name}\r\n".encode())
            for i in range(0, len(seq), 100):
                raw_parts.append((seq[i : i + 100] + "\r\n").encode())
        fa.write_bytes(b"".join(raw_parts))

        ref_dir = self.root / "ref_abc"; ref_dir.mkdir()
        ref_plan = db._plan_whole_record_chunks_from_fasta(
            fa, max_chunks=2, min_bases=1000, tmp_dir=ref_dir, prefix="ref",
            scratch_budget=db._ScratchBudget(),
        )
        self.assertIsNotNone(ref_plan)
        self.assertEqual(ref_plan["name_to_ordinal"], {"a": 0, "b": 1, "c": 2})

        fai = Path(str(fa) + ".fai")
        # Case 1: swapped names (b, a, c)
        fai.write_text("b\t5000\t0\t100\t102\na\t3000\t0\t100\t102\nc\t2000\t0\t100\t102\n")
        d1 = self.root / "swap_abc"; d1.mkdir()
        p1 = db._plan_whole_record_chunks_from_fasta(
            fa, max_chunks=2, min_bases=1000, tmp_dir=d1, prefix="s",
            scratch_budget=db._ScratchBudget(),
        )
        self.assertIsNotNone(p1)
        self.assertEqual(p1["name_to_ordinal"], {"a": 0, "b": 1, "c": 2})
        self.assertEqual([p.read_bytes() for p in p1["chunk_paths"]], [p.read_bytes() for p in ref_plan["chunk_paths"]])

        # Case 2: two-column .fai with correct names and wrong lengths (would put [c] vs [a, b])
        fai.write_text("a\t1000\nb\t1000\nc\t9000\n")
        d2 = self.root / "badlen_abc"; d2.mkdir()
        p2 = db._plan_whole_record_chunks_from_fasta(
            fa, max_chunks=2, min_bases=1000, tmp_dir=d2, prefix="l",
            scratch_budget=db._ScratchBudget(),
        )
        self.assertIsNotNone(p2)
        self.assertEqual(p2["name_to_ordinal"], {"a": 0, "b": 1, "c": 2})
        self.assertEqual([p.read_bytes() for p in p2["chunk_paths"]], [p.read_bytes() for p in ref_plan["chunk_paths"]])

    def test_whole_record_chunking_guardrails_and_lpt_balance(self):
        """Never slice a record; single-part cap disables chunking; LPT balances uneven contigs; non-monotonic merge raises."""
        rng = random.Random(20261211)
        lengths = [100_000, 90_000, 80_000, 20_000, 15_000, 10_000]
        bins = db._assign_lpt_bins(lengths, 3)
        loads = [0, 0, 0]
        for l, b in zip(lengths, bins):
            loads[b] += l
        self.assertEqual(sorted(loads), [100_000, 105_000, 110_000])

        single_fa = self.root / "single_giant.fa"
        single_fa.write_text(f">only_one\n{_dna(rng, 12000)}\n")
        self.assertIsNone(
            db._plan_whole_record_chunks_from_fasta(
                single_fa, max_chunks=4, min_bases=1000, tmp_dir=self.root, prefix="t"
            )
        )

        multi_fa = self.root / "multi.fa"
        seqs = {f"r{i}": _dna(rng, n) for i, n in enumerate([6000, 1000, 5000, 2000, 4000, 1500])}
        multi_fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        plan = db._plan_whole_record_chunks_from_fasta(
            multi_fa, max_chunks=3, min_bases=1000, tmp_dir=self.root, prefix="m"
        )
        self.assertIsNotNone(plan)
        self.addCleanup(db._SCRATCH_BUDGET.release, plan["scratch_token"])
        self.assertEqual(len(plan["chunk_paths"]), 3)
        seen_back = {}
        for cpath in plan["chunk_paths"]:
            ords = []
            for name, seq in db.fasta(cpath):
                self.assertNotIn(name, seen_back)
                seen_back[name] = seq
                ords.append(plan["name_to_ordinal"][name])
            self.assertEqual(ords, sorted(ords))
        self.assertEqual(seen_back, seqs)

        wL, wR = _dna(rng, 4200), _dna(rng, 4200)
        pool = self.root / "guard_pool.fa"
        pool.write_text(f">q0\n{wL + _dna(rng, 800) + wR}\n>q1\n{wL + _dna(rng, 900) + wR}\n")
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000), patch.object(
            db, "SINGLE_PART_TARGET_MAX_BASES", 100
        ), patch.object(db, "_plan_whole_record_chunks_from_fasta") as mock_plan:
            res = db.scan(pool, {"g": (wL, wR)}, "external", 500, 200000, 4, self.root, parallel=True)
            mock_plan.assert_not_called()
            self.assertEqual(len(res["g"]), 2)

        bad_paf = self.root / "bad.paf"
        bad_paf.write_text(
            "r2\t10\t0\t10\t+\tw0L\t10\t0\t10\t10\t10\t60\n"
            "r0\t10\t0\t10\t+\tw0L\t10\t0\t10\t10\t10\t60\n"
        )
        with self.assertRaisesRegex(RuntimeError, "Non-monotonic"):
            db._merge_chunk_pafs([bad_paf], self.root / "merged_bad.paf", plan["name_to_ordinal"])

    def test_thread_budget_never_oversubscribed(self):
        """Concurrent minimap2 active -t sum must never exceed `threads` in scan or scan_libraries."""
        rng = random.Random(20261212)
        wL, wR = _dna(rng, 4200), _dna(rng, 4200)
        pool = self.root / "budget_pool.fa"
        pool.write_text("".join(f">q{i}\n{wL + _dna(rng, 700 + i * 50) + wR}\n" for i in range(4)))
        self.assertLess(pool.stat().st_size, 50_000)
        real_standalone = db._run_standalone_process

        for budget in (1, 2, 3, 4, 6):
            active_threads = 0
            peak_threads = 0
            lock = threading.Lock()

            def tracked_standalone(cmd, *args, **kwargs):
                nonlocal active_threads, peak_threads
                t_val = int(cmd[cmd.index("-t") + 1])
                with lock:
                    active_threads += t_val
                    peak_threads = max(peak_threads, active_threads)
                try:
                    time.sleep(0.02)
                    return real_standalone(cmd, *args, **kwargs)
                finally:
                    with lock:
                        active_threads -= t_val

            with patch.object(db, "_run_standalone_process", side_effect=tracked_standalone), patch.object(
                db, "QUERY_CHUNK_MIN_BASES", 5000
            ):
                db.scan(pool, {"g": (wL, wR)}, "ont", 500, 200000, budget, self.root, parallel=True)
            self.assertLessEqual(peak_threads, budget, f"scan oversubscribed: {peak_threads} > {budget}")

        pool2 = self.root / "budget_pool2.fa"
        pool2.write_bytes(pool.read_bytes())
        for budget in (1, 2, 3, 4, 6):
            active_threads = 0
            peak_threads = 0
            lock = threading.Lock()

            def tracked_lib(cmd, *args, **kwargs):
                nonlocal active_threads, peak_threads
                t_val = int(cmd[cmd.index("-t") + 1])
                with lock:
                    active_threads += t_val
                    peak_threads = max(peak_threads, active_threads)
                try:
                    time.sleep(0.02)
                    return real_standalone(cmd, *args, **kwargs)
                finally:
                    with lock:
                        active_threads -= t_val

            with patch.object(db, "_run_standalone_process", side_effect=tracked_lib):
                db.scan_libraries(
                    [("hifi", pool), ("ont", pool2)],
                    {"g": (wL, wR)},
                    500,
                    200000,
                    budget,
                    self.root,
                    parallel=True,
                )
            self.assertLessEqual(peak_threads, budget, f"scan_libraries oversubscribed: {peak_threads} > {budget}")

    def test_broker_grant_queue_retry_and_parity(self):
        """Broker-supervised scan retries queued leases, respects granted CPU, produces byte-identical PAFs, and leaves 0 active leases."""
        rng = random.Random(20261213)
        wL, wR = _dna(rng, 4400), _dna(rng, 4400)
        pool = self.root / "broker_pool.fa"
        pool.write_text(f">m1\n{wL + _dna(rng, 900) + wR}\n>m2\n{db.rc(wL + _dna(rng, 1000) + wR)}\n")
        self.assertLess(pool.stat().st_size, 50_000)
        wings = {"g1": (wL, wR)}

        serial_pafs = {}
        serial_found = db.scan(pool, wings, "external", 500, 200000, 1, self.root, parallel=False, paf_out=serial_pafs)

        sock = self.root / "broker_parity.sock"
        with _MockResourceBroker(sock, token="tok-abc", grant_cpu=1, queue_first_n=2) as brk:
            env_patch = {
                "CGAT_RESOURCE_BROKER": str(sock),
                "CGAT_RESOURCE_TOKEN": "tok-abc",
                "CGAT_RESOURCE_SCOPE": "gap.degap:parity",
            }
            broker_pafs = {}
            with patch.dict(os.environ, env_patch, clear=False):
                broker_found = db.scan(
                    pool, wings, "external", 500, 200000, 4, self.root, parallel=True, paf_out=broker_pafs
                )
            self.assertEqual(broker_pafs, serial_pafs)
            self.assertEqual(dict(broker_found), dict(serial_found))
            self.assertEqual(len(brk.requests), 5)  # 2 queued + 3 granted (1 combined LR Pass-1 + 2 Pass-2)
            self.assertEqual(len(brk.started_msgs), 3)
            self.assertEqual(len(brk.finished_msgs), 3)
            self.assertEqual(len(brk.active_leases), 0)
            for req in brk.requests:
                self.assertEqual(req["scope"], "gap.degap:parity")
                self.assertEqual(req["stage"], "minimap2")
                self.assertGreaterEqual(req["scratch_bytes"], 1024 * 1024)
            for fin in brk.finished_msgs:
                self.assertEqual(fin["exit_status"], "ok")

    def test_broker_fail_closed_unavailable_denied_unsupported_malformed(self):
        """Missing socket, invalid token, unsupported, malformed JSON, and immediate close all fail closed."""
        rng = random.Random(20261214)
        wL, wR = _dna(rng, 4200), _dna(rng, 4200)
        pool = self.root / "fail_pool.fa"
        pool.write_text(f">m1\n{wL + _dna(rng, 800) + wR}\n")
        wings = {"g1": (wL, wR)}

        missing_sock = self.root / "missing.sock"
        with patch.dict(
            os.environ,
            {"CGAT_RESOURCE_BROKER": str(missing_sock), "CGAT_RESOURCE_TOKEN": "tok"},
            clear=False,
        ), patch.object(db, "_run_standalone_process", side_effect=AssertionError("must not fall back")):
            with self.assertRaises(db.BrokerUnavailableError):
                db.scan(pool, wings, "external", 500, 200000, 2, self.root, parallel=True)

        sock = self.root / "fail_modes.sock"
        for label, broker_kw, env_tok, err_re in [
            ("denied", {"token": "right"}, "wrong", "denied"),
            ("unsupported", {"token": "tok", "unsupported_reason": "exceeds_job_cap"}, "tok", "unsupported"),
            ("malformed", {"token": "tok", "malformed_json": True}, "tok", "invalid JSON"),
            ("close", {"token": "tok", "close_immediately": True}, "tok", "Incomplete|communication failed"),
        ]:
            with self.subTest(label=label):
                with _MockResourceBroker(sock, **broker_kw):
                    with patch.dict(
                        os.environ,
                        {"CGAT_RESOURCE_BROKER": str(sock), "CGAT_RESOURCE_TOKEN": env_tok},
                        clear=False,
                    ):
                        with self.assertRaisesRegex(db.BrokerUnavailableError, err_re):
                            db.scan(pool, wings, "external", 500, 200000, 2, self.root, parallel=True)

    def test_opt1_single_combined_lr_pass1_preserves_paralogous_and_asymmetric_overlap_bridges(self):
        """Opt 1: Pass-1 runs ONE combined wings_LR.fa scan per library and preserves MAPQ=0 paralogous & asymmetric negative-gap bridges."""
        rng = random.Random(20261230)
        # 1) High-overlap paralogous L & R flanks (8 kb shared overlap out of 10.5 kb wings):
        #    Combined wings_LR.fa drops BOTH sides to MAPQ=0 in Pass-1, yet Opt-1 rescues it
        #    and independent Pass-2 wings_L.fa / wings_R.fa recovers MAPQ=60 on both sides!
        para_ov = _dna(rng, 8000)
        para_L = _dna(rng, 2500) + para_ov
        para_R = para_ov + _dna(rng, 2500)
        para_mol = para_L + para_R[len(para_ov):]

        # 2) Asymmetric negative-gap overlap: 18 kb L wing + 9 kb R wing sharing a 6.5 kb overlap
        #    (query overlap = 6.5/9 = 72% > 50% mask-level, score ratio ~ 0.45 < 0.8 default -p).
        ov = _dna(rng, 6500)
        ov_mut = list(ov)
        for pos in range(100, 6400, 150):
            ov_mut[pos] = "A" if ov_mut[pos] != "A" else "T"
        ov_R = "".join(ov_mut)
        asym_L = _dna(rng, 11500) + ov
        asym_R = ov_R + _dna(rng, 2500)
        asym_mol = asym_L + asym_R[len(ov_R):]

        # 3) Positive-gap bridge alongside the paralogous gaps
        pos_L, pos_R = _dna(rng, 4600), _dna(rng, 4600)
        pos_ins = _dna(rng, 850)
        pos_mol = pos_L + pos_ins + pos_R

        pool = self.root / "opt1_paralog_asym.fa"
        pool.write_text(
            f">para_donor\n{para_mol}\n>asym_donor\n{asym_mol}\n>pos_donor\n{pos_mol}\n"
        )
        wings = {
            "g_para": (para_L, para_R),
            "g_asym": (asym_L, asym_R),
            "g_pos": (pos_L, pos_R),
        }

        seen_calls = []
        real_job = db._run_minimap2_job

        def spy_job(job, desired_cpu, broker, **kwargs):
            seen_calls.append((job[0], Path(job[1]).name, desired_cpu))
            return real_job(job, desired_cpu, broker, **kwargs)

        pafs = {}
        with patch.object(db, "_run_minimap2_job", side_effect=spy_job):
            found = db.scan(pool, wings, "external", 500, 200000, 4, self.root, parallel=True, paf_out=pafs)

        pass1_calls = [c for c in seen_calls if ".pass1." in c[0]]
        pass2_calls = [c for c in seen_calls if ".pass2." in c[0]]
        self.assertEqual(len(pass1_calls), 1, f"Pass-1 must invoke minimap2 once per library: {pass1_calls}")
        self.assertEqual(pass1_calls[0][1], "wings_LR.fa")
        self.assertEqual(pass1_calls[0][2], 4, "Single Pass-1 job must receive full thread budget")
        self.assertEqual(sorted(c[1] for c in pass2_calls), ["wings_L.fa", "wings_R.fa"])
        self.assertIn("screen_LR.paf", pafs)

        # Confirm para_donor genuinely had MAPQ=0 in combined Pass-1 yet recovered MAPQ=60 in Pass-2!
        para_p1_mqs = [
            int(l.split("\t")[11])
            for l in pafs["screen_LR.paf"].decode().splitlines()
            if l.startswith("para_donor\t")
        ]
        self.assertTrue(para_p1_mqs and all(m == 0 for m in para_p1_mqs), para_p1_mqs)
        self.assertEqual(len(found["g_para"]), 1)
        self.assertEqual(found["g_para"][0]["length"], -8000)
        self.assertEqual([a["mapq"] for a in found["g_para"][0]["anchors"]], [60, 60])

        self.assertEqual(len(found["g_asym"]), 1)
        self.assertLess(found["g_asym"][0]["length"], -6000)
        self.assertEqual(found["g_asym"][0]["right_trim"], len(ov_R))

        self.assertEqual(len(found["g_pos"]), 1)
        self.assertEqual(found["g_pos"][0]["seq"], pos_ins)

    def test_opt2_one_side_strong_cap_determinism_and_fast_fasta_extractors(self):
        """Opt 2: per-(gap, side) Top-N cap keeps 100% dual hits + deterministic Top-N one-side reads; fast .fai & binary extractors."""
        rng = random.Random(20261231)
        wL, wR = _dna(rng, 6000), _dna(rng, 6000)
        wings = {"g1": (wL, wR)}
        ins = _dna(rng, 900)

        # 2 true dual-side bridging reads
        dual_1 = wL + ins + wR
        dual_2 = db.rc(wL + _dna(rng, 950) + wR)

        # 6 one-sided strong overhang reads on L with distinct overhang lengths (+ tie-break pair)
        # Note: all qlen >= 12000, span = 6000 >= 4500, near_gap = True, overhang >= 6000 >= 4500.
        one_L = [
            ("oneL_6k", wL + _dna(rng, 6200)),
            ("oneL_8k_b", wL + _dna(rng, 8000)),
            ("oneL_8k_a", wL + _dna(rng, 8000)),  # exact tie with oneL_8k_b -> 'oneL_8k_a' wins tie-break!
            ("oneL_9k", wL + _dna(rng, 9200)),
            ("oneL_7k", wL + _dna(rng, 7000)),
            ("oneL_10k", wL + _dna(rng, 10400)),
        ]
        # 4 one-sided strong overhang reads on R
        one_R = [
            ("oneR_6k", _dna(rng, 6200) + wR),
            ("oneR_9k", _dna(rng, 9500) + wR),
            ("oneR_7k", _dna(rng, 7200) + wR),
            ("oneR_10k", _dna(rng, 10500) + wR),
        ]
        all_recs = [("dual_1", dual_1), ("dual_2", dual_2)] + one_L + one_R

        def run_with_order(recs, fname):
            pool = self.root / fname
            pool.write_text("".join(f">{k}\n{v}\n" for k, v in recs))
            captured_dual = []
            real_job = db._run_minimap2_job

            def capture_dual(job, desired_cpu, broker, **kwargs):
                if ".pass2." in job[0] and not captured_dual:
                    captured_dual.extend(k for k, _ in db.fasta(job[2]))
                return real_job(job, desired_cpu, broker, **kwargs)

            with patch.object(db, "MAX_ONE_SIDE_STRONG_PER_WING", 3), patch.object(
                db, "_run_minimap2_job", side_effect=capture_dual
            ):
                found = db.scan(pool, wings, "ont", 500, 200000, 1, self.root, parallel=False)
            return set(captured_dual), found

        ids_fwd, found_fwd = run_with_order(all_recs, "cap_fwd.fa")
        ids_rev, found_rev = run_with_order(list(reversed(all_recs)), "cap_rev.fa")

        expected_dual_ids = {
            "dual_1", "dual_2",
            "oneL_10k", "oneL_9k", "oneL_8k_a",  # Top-3 on (g1, L), tie broken by read_id
            "oneR_10k", "oneR_9k", "oneR_7k",    # Top-3 on (g1, R)
        }
        self.assertEqual(ids_fwd, expected_dual_ids)
        self.assertEqual(ids_rev, expected_dual_ids, "Top-N cap must be order-independent and deterministic")
        self.assertEqual({r["id"] for r in found_fwd["g1"]}, {"dual_1", "dual_2"})
        self.assertEqual({r["id"] for r in found_rev["g1"]}, {"dual_1", "dual_2"})

        # Fast extractor torture test: wrapped lines, CRLF, '>' inside description, empty record,
        # tiny 17-byte scan chunks (splitting '\n>' and headers across chunk boundaries), and .fai seek!
        fa_path = self.root / "extract_torture.fa"
        fa_bytes = (
            b">rec_0 desc>with>arrows\n"
            b"ACGTACGTAC\nGTTTGCA\n"
            b">empty_rec\n"
            b">rec_1 crlf\r\n"
            b"TTTTAAAA\r\nCCCCGGGG\r\n"
            b">rec_2 tail_no_nl\n"
            b"GGCCAA"
        )
        fa_path.write_bytes(fa_bytes)
        oracle = {k: (s, off) for k, s, off in db.located_fasta(fa_path)}

        # 1) Binary chunked scanner with tiny 17-byte chunks
        with patch.object(db, "_FASTA_SCAN_CHUNK_BYTES", 17):
            got = db._scan_fasta_wanted_binary(fa_path, {"rec_0", "rec_1", "rec_2", "empty_rec"}, frozenset())
        self.assertEqual(list(got.keys()), ["rec_0", "empty_rec", "rec_1", "rec_2"])
        self.assertEqual(got, oracle)

        # 2) Valid .fai index O(1) seek path
        fa_lf = self.root / "extract_fai.fa"
        fa_lf.write_bytes(
            b">r0 note>arrow\nACGTACGT\nTTGGCCAA\n"
            b">r1\nCCCCCCCC\nGGGGGGGG\n"
            b">r2\nAAAATTTT\n"
        )
        fai_lf = Path(str(fa_lf) + ".fai")
        # Build exact .fai offsets
        raw = fa_lf.read_bytes()
        r0_seq_off = raw.index(b"ACGTACGT")
        r1_seq_off = raw.index(b"CCCCCCCC")
        r2_seq_off = raw.index(b"AAAATTTT")
        fai_lf.write_text(
            f"r0\t16\t{r0_seq_off}\t8\t9\n"
            f"r1\t16\t{r1_seq_off}\t8\t9\n"
            f"r2\t8\t{r2_seq_off}\t8\t9\n"
        )
        oracle_lf = {k: (s, off) for k, s, off in db.located_fasta(fa_lf)}
        with patch.object(db, "_scan_fasta_wanted_binary", side_effect=AssertionError("must use .fai O(1) seek")):
            got_fai = db._extract_fasta_records(fa_lf, {"r0", "r2"}, check_duplicate_ids={"r0"})
        self.assertEqual(list(got_fai.keys()), ["r0", "r2"])
        self.assertEqual(got_fai["r0"], oracle_lf["r0"])
        self.assertEqual(got_fai["r2"], oracle_lf["r2"])

        # 3) Truncated .fai falls back cleanly to binary scan and catches trailing duplicates
        fa_dup = self.root / "extract_dup.fa"
        fa_dup.write_bytes(b">d1\nACGTACGT\n>d1\nACGTACGT\n")
        Path(str(fa_dup) + ".fai").write_text("d1\t8\t4\t8\t9\n")  # truncated .fai hides 2nd d1!
        with self.assertRaisesRegex(ValueError, "Duplicate bridge molecule ID: d1"):
            db._extract_fasta_records(fa_dup, {"d1"}, check_duplicate_ids={"d1"})

    def test_opt3_candidate_first_polish_residual_only_fallback_and_pool_binding(self):
        """Opt 3: candidate-first polish avoids parent scan; residual fallback never scans raw parent; fast _pool_binding preserves tamper detection."""
        rng = random.Random(20261232)
        wL, wR = _dna(rng, 5200), _dna(rng, 5200)
        insert = _dna(rng, 2200)
        noisy = list(insert)
        for pos in (300, 1100, 1800):
            noisy[pos] = "G" if noisy[pos] != "G" else "C"
        ont_span = wL + "".join(noisy) + wR

        preproc = self.root / "opt3_preproc"
        pr_dir = preproc / "processed_reads"
        sub_hifi_dir = preproc / "read-subtraction" / "hifi"
        sub_ont_dir = preproc / "read-subtraction" / "ont"
        for d in (pr_dir, sub_hifi_dir, sub_ont_dir):
            d.mkdir(parents=True)

        # Parent pools (distinct files simulating unsubtracted 227 GB raw parent_fasta)
        parent_hifi = pr_dir / "hifi_reads.fa"
        parent_ont = pr_dir / "ont_reads.fa"
        # Filtered residual pools with read-subtraction.json receipts
        filtered_hifi = sub_hifi_dir / "filtered_hifi.fa"
        filtered_ont = sub_ont_dir / "filtered_ont.fa"
        (sub_hifi_dir / "read-subtraction.json").write_text('{"schema":"read-subtraction-v1"}')
        (sub_ont_dir / "read-subtraction.json").write_text('{"schema":"read-subtraction-v1"}')

        # 4 HiFi polishing reads overlapping wings by 900 bp (captured in Pass-1 polish hints!)
        hf_pols = "".join(f">hf_p{i}\n{wL[-900:] + insert + wR[:900]}\n" for i in range(4))
        filtered_hifi.write_text(hf_pols)
        filtered_ont.write_text(f">ont_span\n{ont_span}\n")
        parent_hifi.write_text(f">unrelated_interior\n{_dna(rng, 4000)}\n" + hf_pols)
        parent_ont.write_text(f">unrelated_ont\n{_dna(rng, 4000)}\n>ont_span\n{ont_span}\n")

        work = self.root / "opt3_work"
        jobs = [self._write_job(work, "g1", wL, wR)]
        (Path(jobs[0]["job_dir"]) / "processed_reads").symlink_to(pr_dir.resolve())

        # Case 3a: Candidate-first satisfies MIN_POLISH_RECRUIT_READS=3 -> ZERO Stage-2 full-pool polish scan!
        polish_queries_a = []
        real_job = db._run_minimap2_job

        def spy_job_a(job, desired_cpu, broker, **kwargs):
            if "polish" in job[0]:
                polish_queries_a.append((job[0], Path(job[2]).resolve()))
            return real_job(job, desired_cpu, broker, **kwargs)

        with patch.object(db, "MIN_POLISH_RECRUIT_READS", 3), patch.object(
            db, "_run_minimap2_job", side_effect=spy_job_a
        ), patch.object(db, "located_fasta", side_effect=AssertionError("must not call slow located_fasta")):
            db.batch_read_plan(
                jobs,
                preproc,
                500,
                200000,
                2,
                work,
                pools=[("hifi", filtered_hifi), ("ont", filtered_ont)],
                polishing_pools=[("hifi", parent_hifi), ("ont", parent_ont)],
            )

        self.assertTrue(any("polish_cand" in name for name, _ in polish_queries_a), polish_queries_a)
        self.assertFalse(
            any(q in {parent_hifi.resolve(), parent_ont.resolve(), filtered_hifi.resolve(), filtered_ont.resolve()} for _, q in polish_queries_a),
            f"Candidate-first must avoid full-pool polish minimap2: {polish_queries_a}",
        )
        plan_a = json.loads((Path(jobs[0]["job_dir"]) / "read-bridge-plan.json").read_text())
        self.assertEqual(len(plan_a["polishing_reads"]), 4)
        self.assertTrue(all(p.get("pool") == "working" for p in plan_a["polishing_reads"]))

        # Verify read_bridge() seeks 'pool: working' polishing reads cleanly from filtered_hifi!
        base_cfg = SimpleNamespace(
            out=jobs[0]["job_dir"],
            seqleft=str(Path(jobs[0]["job_dir"]) / "seqleft.fasta"),
            seqright=str(Path(jobs[0]["job_dir"]) / "seqright.fasta"),
            edge=500,
            thread=1,
            data_type="ont",
            read_bridge_plan=str(Path(jobs[0]["job_dir"]) / "read-bridge-plan.json"),
            reads_info={"working_hifi": str(filtered_hifi.resolve()), "working_ont": str(filtered_ont.resolve())},
        )
        search = SimpleNamespace(winner=None, status="terminal", families={}, max_length=200000)
        res_bridge = db.read_bridge(search, base_cfg, (wL, wR))
        self.assertIsNotNone(res_bridge)

        # Case 3b: Under-recruited gap (interior-only polishing reads don't hit wings) falls back to
        # verified read-subtracted residual pool ONLY, NEVER scanning raw parent_fasta!
        wide_ins = _dna(rng, 8000)
        filtered_ont.write_text(f">ont_wide\n{wL + wide_ins + wR}\n")
        filtered_hifi.write_text(f">hf_int1\n{wide_ins[1000:7000]}\n>hf_int2\n{wide_ins[1200:7200]}\n")
        parent_hifi.write_text(f">parent_only\n{wide_ins[500:6500]}\n")
        parent_ont.write_text(f">ont_wide\n{wL + wide_ins + wR}\n")

        polish_queries_b = []

        def spy_job_b(job, desired_cpu, broker, **kwargs):
            if "polish" in job[0]:
                polish_queries_b.append((job[0], Path(job[2]).resolve()))
            return real_job(job, desired_cpu, broker, **kwargs)

        with patch.object(db, "_run_minimap2_job", side_effect=spy_job_b):
            db.batch_read_plan(
                jobs,
                preproc,
                500,
                200000,
                2,
                work,
                pools=[("hifi", filtered_hifi), ("ont", filtered_ont)],
                polishing_pools=[("hifi", parent_hifi), ("ont", parent_ont)],
            )
        self.assertFalse(
            any(q in {parent_hifi.resolve(), parent_ont.resolve()} for _, q in polish_queries_b),
            f"Verified read-subtracted fallback must NEVER scan raw parent_fasta: {polish_queries_b}",
        )
        plan_b = json.loads((Path(jobs[0]["job_dir"]) / "read-bridge-plan.json").read_text())
        self.assertEqual({p["id"] for p in plan_b["polishing_reads"]}, {"hf_int1", "hf_int2"})
        self.assertTrue(all(p.get("pool") == "working" for p in plan_b["polishing_reads"]))

        # Case 3c: _pool_binding / _verify_pool small-file mid-file tamper detection + large-file sampled-v1
        small_fa = self.root / "small_bind.fa"
        small_fa.write_bytes(b">s\n" + b"A" * 4000 + b"\n")
        small_meta = db._pool_binding(small_fa)
        self.assertNotIn("binding_mode", small_meta)
        # Single-byte mid-file edit with restored mtime MUST fail verification!
        st = small_fa.stat()
        raw_small = bytearray(small_fa.read_bytes())
        raw_small[2000] = ord("C")
        small_fa.write_bytes(bytes(raw_small))
        os.utime(small_fa, ns=(st.st_atime_ns, st.st_mtime_ns))
        with self.assertRaises(ValueError):
            db._verify_pool(small_fa, small_meta)

        # Large-file (> _POOL_FULL_SHA_MAX_BYTES) sampled-v1 mode avoids full content_hash
        big_fa = self.root / "big_bind.fa"
        big_fa.write_bytes(b">b\n" + b"ACGT" * 1024 + b"\n")
        with patch.object(db, "_POOL_FULL_SHA_MAX_BYTES", 1024), patch.object(
            db, "_POOL_SAMPLE_CHUNK_BYTES", 64
        ):
            with patch("FamilyTools.content_hash", side_effect=AssertionError("must not full-hash large pool")):
                big_meta = db._pool_binding(big_fa)
                self.assertEqual(big_meta["binding_mode"], "sampled-v1")
                db._verify_pool(big_fa, big_meta)
                # Mutating middle chunk even with restored mtime MUST raise ValueError!
                st_b = big_fa.stat()
                raw_b = bytearray(big_fa.read_bytes())
                raw_b[len(raw_b) // 2] = ord("N")
                big_fa.write_bytes(bytes(raw_b))
                os.utime(big_fa, ns=(st_b.st_atime_ns, st_b.st_mtime_ns))
                with self.assertRaises(ValueError):
                    db._verify_pool(big_fa, big_meta)

    def test_opt4_thread_utilization_wave_and_weighted_library_shares(self):
        """Opt 4: single Pass-1 job uses full budget; chunked wave avoids -t 2 starvation; size-weighted library shares sum strictly to budget."""
        # 1) Chunked wave with 16 threads across 8 jobs must give 4 workers x -t 4 (not 8 x -t 2)
        t_fa = self.root / "t4.fa"
        q_fa = self.root / "q4.fa"
        t_fa.write_text(">t\n" + "ACGT" * 100 + "\n")
        q_fa.write_text(">q\n" + "ACGT" * 100 + "\n")
        jobs = [(f"j{i}", t_fa, q_fa, self.root / f"o{i}.paf", "map-ont", ("--secondary=no",)) for i in range(8)]
        seen_cpus = []

        def fake_job(job, desired_cpu, broker, **kwargs):
            seen_cpus.append(desired_cpu)

        with patch.object(db, "_run_minimap2_job", side_effect=fake_job):
            db._run_minimap2_wave(jobs, 16, parallel=True, is_chunked=True)
        self.assertEqual(seen_cpus, [4] * 8, f"Expected -t 4 per chunked worker at budget=16, got {seen_cpus}")

        # 2) Size-weighted library thread split gives ONT proportionally more threads than HiFi
        hf = self.root / "w_hifi.fa"
        ont = self.root / "w_ont.fa"
        hf.write_bytes(b"A" * 6800)
        ont.write_bytes(b"A" * 12600)
        shares = db._weighted_library_threads([("hifi", hf), ("ont", ont)], 20)
        self.assertEqual(sum(shares), 20)
        self.assertEqual(shares, [7, 13])

    def test_carbon_p0_1_short_interior_contigs_and_hor_one_side_strong_recovery(self):
        """P0-1: combined wings_LR.fa Pass-1 must recover 3-gap, 2-gap (multi-gap & 11 kb), and short-contig+HOR bridges."""
        rng = random.Random(20261240)

        # 1) 3-gap layout: gap_0 -- contig_D (15 kb) -- gap_1 -- contig_C (15 kb) -- gap_2
        #    Both w1L (== w0R) and w1R (== w2L) get MAPQ=0 in combined wings_LR.fa!
        flank_0L = _dna(rng, 15000)
        contig_D = _dna(rng, 15000)
        contig_C = _dna(rng, 15000)
        flank_2R = _dna(rng, 15000)
        ins_g1 = _dna(rng, 1200)
        read_g1 = contig_D[-8000:] + ins_g1 + contig_C[:8000]
        wings_3gap = {
            "gap_0": (flank_0L, contig_D),
            "gap_1": (contig_D, contig_C),
            "gap_2": (contig_C, flank_2R),
        }
        pool_3gap = self.root / "p0_3gap.fa"
        pool_3gap.write_text(f">read_g1\n{read_g1}\n")

        for plat in ("hifi", "ont", "external"):
            with self.subTest(case="3-gap", platform=plat):
                pafs = {}
                found = db.scan(pool_3gap, wings_3gap, plat, 500, 200000, 2, self.root, parallel=True, paf_out=pafs)
                p1_mqs = [
                    int(l.split("\t")[11])
                    for l in pafs["screen_LR.paf"].decode().splitlines()
                    if l.startswith("read_g1\t")
                ]
                self.assertTrue(p1_mqs and all(m == 0 for m in p1_mqs), (plat, p1_mqs))
                self.assertEqual([r["id"] for r in found["gap_1"]], ["read_g1"])
                self.assertEqual(found["gap_1"][0]["seq"], ins_g1)

        # 2) 2-gap layout: contig_A -- gap_1 -- contig_C (15 kb) -- gap_2 -- contig_B
        #    Recover BOTH a multi-gap spanning contig (gap_1 + gap_2) AND an 11 kb read (4 kb A + 1 kb ins + 6 kb C).
        contig_A = _dna(rng, 15000)
        contig_B = _dna(rng, 15000)
        ins_1 = _dna(rng, 1000)
        ins_2 = _dna(rng, 1100)
        ctg_span_both = contig_A[-6000:] + ins_1 + contig_C + ins_2 + contig_B[:6000]
        hifi_11k = contig_A[-4000:] + ins_1 + contig_C[:6000]
        wings_2gap = {
            "gap_1": (contig_A, contig_C),
            "gap_2": (contig_C, contig_B),
        }
        pool_2gap = self.root / "p0_2gap.fa"
        pool_2gap.write_text(f">ctg_span_both\n{ctg_span_both}\n>hifi_11k\n{hifi_11k}\n")

        for plat in ("external", "hifi", "ont"):
            with self.subTest(case="2-gap", platform=plat):
                found = db.scan(pool_2gap, wings_2gap, plat, 500, 200000, 2, self.root, parallel=True)
                self.assertEqual({r["id"] for r in found["gap_1"]}, {"ctg_span_both", "hifi_11k"})
                self.assertEqual([r["id"] for r in found["gap_2"]], ["ctg_span_both"])
                self.assertEqual(found["gap_2"][0]["seq"], ins_2)

        # 3) Short <=50.5 kb contig on L (MAPQ=0 via w0R==w1L) + repeated HOR-like flank on R (MAPQ=0 on 50 kb wing,
        #    unique on 10 kb terminal window): must enter one_side_strong and recover bridge via Pass-2B 10 kb HOR rescue!
        hor_block = _dna(rng, 10000)
        hor_wing_R = (hor_block + _dna(rng, 12000) + hor_block + _dna(rng, 12000) + hor_block)[:50500]
        ins_hor = _dna(rng, 1200)
        read_hor = contig_D[-8000:] + ins_hor + hor_block[:6000]
        # Decoy hitting ONLY the internally repeated HOR wing (must NOT enter one_side_strong)
        decoy_hor_only = _dna(rng, 6000) + hor_block[:6000] + _dna(rng, 6000)
        wings_hor = {
            "gap_0": (flank_0L, contig_D),
            "gap_1": (contig_D, hor_wing_R),
        }
        pool_hor = self.root / "p0_short_hor.fa"
        pool_hor.write_text(f">read_hor\n{read_hor}\n>decoy_hor_only\n{decoy_hor_only}\n")

        for plat in ("hifi", "ont"):
            with self.subTest(case="short-contig-plus-hor", platform=plat):
                captured_dual = []
                real_job = db._run_minimap2_job

                def capture_dual(job, desired_cpu, broker, **kwargs):
                    if ".pass2." in job[0] and not captured_dual:
                        captured_dual.extend(k for k, _ in db.fasta(job[2]))
                    return real_job(job, desired_cpu, broker, **kwargs)

                pafs = {}
                with patch.object(db, "_run_minimap2_job", side_effect=capture_dual):
                    found = db.scan(pool_hor, wings_hor, plat, 500, 200000, 2, self.root, parallel=True, paf_out=pafs)
                self.assertIn("read_hor", captured_dual, "Short-contig + HOR read must enter one_side_strong")
                self.assertNotIn("decoy_hor_only", captured_dual, "Internally repeated HOR-only decoy must not enter one_side_strong")
                self.assertEqual([r["id"] for r in found["gap_1"]], ["read_hor"])
                self.assertEqual(found["gap_1"][0]["seq"], ins_hor)

    def test_carbon_p1_1_polish_hint_ranking_and_stage1_interior_coverage_gate(self):
        """P1-1: polish_hints_by_wing filters near_gap & overhang>=500 (balanced Top-60/side); Stage-1 coverage gate triggers Stage-2 for 35 kb draft."""
        rng = random.Random(20261241)
        wL, wR = _dna(rng, 30000), _dna(rng, 30000)
        wings = {"g1": (wL, wR)}

        # 1) Verify 0-overhang wing-interior reads (long span=12 kb) NEVER evict gap-entering reads (span=900, overhang=4000)
        #    and L/R buckets are balanced (Top-2 per side when MAX_POLISH_CANDIDATES_PER_GAP=4).
        recs = []
        for i in range(6):
            # Wing-interior reads deep inside wL (10 kb away from gap edge, overhang = 0!)
            recs.append((f"wing_int_{i}", wL[2000 + i * 500 : 14000 + i * 500]))
        # Gap-entering L reads (span=900, overhang varies)
        recs.append(("L_short_ov", wL[-900:] + _dna(rng, 1000)))
        recs.append(("L_mid_ov", wL[-900:] + _dna(rng, 3000)))
        recs.append(("L_long_ov", wL[-900:] + _dna(rng, 5000)))
        # Gap-entering R reads (span=900, overhang varies)
        recs.append(("R_short_ov", _dna(rng, 1200) + wR[:900]))
        recs.append(("R_mid_ov", _dna(rng, 3200) + wR[:900]))
        recs.append(("R_long_ov", _dna(rng, 5200) + wR[:900]))
        hint_pool = self.root / "p1_hints.fa"
        hint_pool.write_text("".join(f">{k}\n{v}\n" for k, v in recs))

        pol_cands = {}
        with patch.object(db, "MAX_POLISH_CANDIDATES_PER_GAP", 4):
            db.scan(hint_pool, wings, "hifi", 500, 200000, 1, self.root, parallel=False, _polish_candidates=pol_cands)
        self.assertEqual(
            set(pol_cands.keys()),
            {"L_long_ov", "L_mid_ov", "R_long_ov", "R_mid_ov"},
            f"Expected balanced Top-2 gap-entering reads per side with zero wing-interior reads: {sorted(pol_cands)}",
        )

        # 2) Stage-1 interior coverage gate: 35 kb draft with 35 junction-edge HiFi reads (18 L-edge covering [0, 12.5 kb],
        #    17 R-edge covering [22.5 kb, 35 kb] -> 0x coverage in middle 10 kb [12.5 kb, 22.5 kb]) MUST trigger Stage-2
        #    working_pools fallback and recruit interior reads covering the middle 10 kb!
        draft_35k = _dna(rng, 35000)
        drafts = {"g1": draft_35k}
        preproc = self.root / "p1_cov_preproc"
        sub_hifi_dir = preproc / "read-subtraction" / "hifi"
        raw_dir = preproc / "processed_reads"
        sub_hifi_dir.mkdir(parents=True)
        raw_dir.mkdir(parents=True)
        (sub_hifi_dir / "read-subtraction.json").write_text('{"schema":"read-subtraction-v1"}')

        edge_records = {}
        working_lines = []
        # 18 L-edge reads covering [0, 12500] and 17 R-edge reads covering [22500, 35000]
        for i in range(18):
            rid = f"hf_edge_L_{i:02d}"
            seq = wL[-2000:] + draft_35k[:12500]
            edge_records[rid] = (seq, 0)
            working_lines.append(f">{rid}\n{seq}\n")
        for i in range(17):
            rid = f"hf_edge_R_{i:02d}"
            seq = draft_35k[22500:] + wR[:2000]
            edge_records[rid] = (seq, 0)
            working_lines.append(f">{rid}\n{seq}\n")
        # 8 interior reads in working_pools covering the 0x middle [11000, 24000]
        interior_ids = set()
        for i in range(8):
            rid = f"hf_interior_{i:02d}"
            interior_ids.add(rid)
            seq = draft_35k[11000:24000]
            working_lines.append(f">{rid}\n{seq}\n")

        working_hifi = sub_hifi_dir / "filtered_hifi.fa"
        working_hifi.write_text("".join(working_lines))
        parent_hifi = raw_dir / "hifi_reads.fa"
        parent_hifi.write_text(f">parent_only\n{draft_35k[10000:25000]}\n")

        polish_calls = []
        real_job = db._run_minimap2_job

        def spy_polish(job, desired_cpu, broker, **kwargs):
            polish_calls.append((job[0], Path(job[2]).resolve()))
            return real_job(job, desired_cpu, broker, **kwargs)

        with patch.object(db, "_run_minimap2_job", side_effect=spy_polish):
            ptrs = db._recruit_polishing_pointers(
                [("hifi", parent_hifi)],
                drafts,
                {"g1": set()},
                2,
                self.root,
                parallel=True,
                candidate_pools={"hifi": edge_records},
                working_pools=[("hifi", working_hifi)],
            )

        self.assertTrue(any("polish_cand" in name for name, _ in polish_calls), polish_calls)
        self.assertTrue(
            any("polish_recruit" in name and q == working_hifi.resolve() for name, q in polish_calls),
            f"Incomplete interior coverage on 35 kb draft with 35 edge reads MUST trigger Stage-2 working_pools fallback: {polish_calls}",
        )
        self.assertFalse(
            any(q == parent_hifi.resolve() for _, q in polish_calls),
            f"Verified read-subtracted fallback must never scan raw parent_hifi: {polish_calls}",
        )
        recruited = {p["id"] for p in ptrs["g1"]}
        self.assertEqual(len(recruited), 43)  # 35 edge + 8 interior
        self.assertTrue(interior_ids.issubset(recruited), f"Missing interior reads: {interior_ids - recruited}")

        # 3) Stage-1 saturation (60 edge reads = 30 L + 30 R, 0x in middle 10 kb): Stage-2 MUST still
        #    evict excess trailing edge reads cleanly (balanced L & R) and recruit all 8 interior reads!
        sat_edge_records = {}
        sat_lines = []
        for i in range(30):
            rid_l = f"sat_L_{i:02d}"
            seq_l = wL[-2000:] + draft_35k[:12500]
            sat_edge_records[rid_l] = (seq_l, 0)
            sat_lines.append(f">{rid_l}\n{seq_l}\n")
            rid_r = f"sat_R_{i:02d}"
            seq_r = draft_35k[22500:] + wR[:2000]
            sat_edge_records[rid_r] = (seq_r, 0)
            sat_lines.append(f">{rid_r}\n{seq_r}\n")
        for i in range(8):
            rid = f"hf_interior_{i:02d}"
            sat_lines.append(f">{rid}\n{draft_35k[11000:24000]}\n")
        sat_working = sub_hifi_dir / "filtered_hifi_sat.fa"
        sat_working.write_text("".join(sat_lines))
        ptrs_sat = db._recruit_polishing_pointers(
            [("hifi", parent_hifi)],
            drafts,
            {"g1": set()},
            2,
            self.root,
            parallel=True,
            candidate_pools={"hifi": sat_edge_records},
            working_pools=[("hifi", sat_working)],
        )
        sat_ids = {p["id"] for p in ptrs_sat["g1"]}
        self.assertEqual(len(sat_ids), 60)
        self.assertTrue(interior_ids.issubset(sat_ids), f"Saturated Stage-1 blocked interior reads: {interior_ids - sat_ids}")
        n_l = sum(1 for r in sat_ids if r.startswith("sat_L_"))
        n_r = sum(1 for r in sat_ids if r.startswith("sat_R_"))
        self.assertGreaterEqual(n_l, 20)
        self.assertGreaterEqual(n_r, 20)

    def test_carbon_p2_1_unsorted_fai_past_eof_and_p2_2_scan_libraries_more_pools_than_threads(self):
        """P2-1: unsorted .fai with earlier row past EOF falls back safely; P2-2: scan_libraries with len(pools) > threads > 1 avoids IndexError."""
        rng = random.Random(20261242)

        # P2-1: Unsorted .fai where row 1 points past EOF while last row matches file_size
        fa = self.root / "p2_unsorted.fa"
        fa.write_bytes(b">r0\nACGTACGT\n>r1\nTTGGCCAA\n")
        raw = fa.read_bytes()
        r0_off = raw.index(b"ACGTACGT")
        r1_off = raw.index(b"TTGGCCAA")
        Path(str(fa) + ".fai").write_text(
            f"bad_row\t8\t{len(raw) + 500}\t8\t9\n"
            f"r0\t8\t{r0_off}\t8\t9\n"
            f"r1\t8\t{r1_off}\t8\t9\n"
        )
        self.assertIsNone(db._extract_fasta_records_via_fai(fa, {"r0"}, frozenset()))
        got = db._extract_fasta_records(fa, {"r0", "r1"}, check_duplicate_ids={"r0"})
        self.assertEqual(got["r0"][0], "ACGTACGT")
        self.assertEqual(got["r1"][0], "TTGGCCAA")

        # P2-2: scan_libraries with 3 pools and threads=2 (len(pools) > total_threads > 1) must not raise IndexError
        wL, wR = _dna(rng, 4200), _dna(rng, 4200)
        ins = _dna(rng, 700)
        pools = []
        for idx, plat in enumerate(("hifi", "ont", "external")):
            p = self.root / f"p2_lib_{idx}_{plat}.fa"
            p.write_text(f">m_{idx}\n{wL + ins + wR}\n")
            pools.append((plat, p))
        res = db.scan_libraries(pools, {"g1": (wL, wR)}, 500, 200000, 2, self.root, parallel=True)
        self.assertEqual({r["id"] for r in res["g1"]}, {"m_0", "m_1", "m_2"})


if __name__ == "__main__":
    unittest.main()
