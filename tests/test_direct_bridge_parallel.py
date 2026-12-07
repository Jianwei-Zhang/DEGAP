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
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import DirectBridge as db


def _dna(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def _wrap_fasta(seq, width=80):
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


class _MockResourceBroker:
    """Minimal Unix-domain socket broker speaking SHARED-CONTRACT-perf-v1.md Section 2."""

    def __init__(
        self,
        sock_path,
        *,
        token="secret-token",
        grant_cpu=2,
        queue_first_n=0,
        deny_reason=None,
        unsupported_reason=None,
        reject_started=False,
        close_immediately=False,
        malformed_json=False,
    ):
        self.sock_path = str(sock_path)
        self.token = token
        self.grant_cpu = grant_cpu
        self.queue_first_n = queue_first_n
        self.deny_reason = deny_reason
        self.unsupported_reason = unsupported_reason
        self.reject_started = reject_started
        self.close_immediately = close_immediately
        self.malformed_json = malformed_json
        self.requests = []
        self.started_msgs = []
        self.finished_msgs = []
        self._lock = threading.Lock()
        self._lease_seq = 0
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
        self._server.listen(32)
        self._server.settimeout(0.1)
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
                msg = json.loads(bytes(buf).split(b"\n", 1)[0].decode("utf-8"))
                resp = self._handle(msg)
                conn.sendall((json.dumps(resp) + "\n").encode("utf-8"))

    def _handle(self, msg):
        if msg.get("token") != self.token:
            return {"status": "denied", "reason": "invalid_token"}
        op = msg.get("op")
        with self._lock:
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
                if self._queued_sent < self.queue_first_n:
                    self._queued_sent += 1
                    return {
                        "status": "queued",
                        "reason": "memory_headroom",
                        "retry_after": 0.02,
                    }
                self._lease_seq += 1
                granted = min(int(msg["desired_cpu"]), self.grant_cpu)
                return {
                    "status": "grant",
                    "lease_id": f"lease-{self._lease_seq}",
                    "cpu": max(1, granted),
                    "peak_bytes": int(msg["peak_bytes"]),
                    "epoch": 1,
                    "expires_mono": time.monotonic() + 60.0,
                    "source": "FastSample",
                    "headroom_bytes": 64 * 1024**3,
                }
            if op == "started":
                self.started_msgs.append(msg)
                if self.reject_started:
                    return {"status": "denied", "reason": "draining"}
                return {"status": "ok"}
            if op == "finished":
                self.finished_msgs.append(msg)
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

    def test_side_concurrent_and_chunked_scan_byte_identical_pafs_external(self):
        """Compete multiple gaps, uneven contig sizes, reverse strand, ties, and tandem alternatives."""
        rng = random.Random(20261207)
        # Gap 1: normal unique bridge + competing donor + decoy
        g1_L, g1_R = _dna(rng, 4500), _dna(rng, 4500)
        g1_ins = _dna(rng, 1400)
        # Gap 2: competing donor shared with Gap 1 + dedicated donor on reverse strand
        g2_L, g2_R = _dna(rng, 4600), _dna(rng, 4600)
        g2_ins = _dna(rng, 1100)
        # Gap 3: tandem repeat tail producing unadmitted tandem_alternative (with baseline)
        g3_core = _dna(rng, 4600) + "C"
        g3_L = g3_core + "TA" * 2400
        g3_R = "G" + _dna(rng, 4600)
        g3_alt_mol = g3_core + "TA" * 250 + _dna(rng, 1200) + g3_R
        # Gap 4: no winner (negative evidence)
        g4_L, g4_R = _dna(rng, 4200), _dna(rng, 4200)

        baseline = self.root / "baseline.fa"
        baseline.write_text(
            f">chr1\n{g1_L}{'N'*100}{g1_R}\n"
            f">chr2\n{g2_L}{'N'*100}{g2_R}\n"
            f">chr3\n{g3_L}{'N'*100}{g3_R}\n"
            f">chr4\n{g4_L}{'N'*100}{g4_R}\n"
        )

        # Build pool with uneven contig lengths, wrapped lines, header comments, and NO trailing newline at EOF.
        records = [
            ("giant_shared_a", g1_L + g1_ins + g1_R + _dna(rng, 2500) + g2_L + g2_ins + g2_R),
            ("small_decoy_0", _dna(rng, 1800)),
            ("rev_g2_donor", db.rc(g2_L + g2_ins + g2_R)),
            ("tie_g1_b", g1_L + g1_ins + g1_R),
            ("tie_g1_a", g1_L + g1_ins + g1_R),
            ("tandem_alt_mol", g3_alt_mol),
            ("small_decoy_1", _dna(rng, 1600)),
        ]
        pool = self.root / "bridge_contigs.fa"
        raw_text = "\n".join(
            f">{name} len={len(seq)}\n{_wrap_fasta(seq, 70)}" for name, seq in records
        )
        # Deliberately omit trailing newline to test chunk writer boundary safety.
        pool.write_text(raw_text)

        wings = {
            "g1": (g1_L, g1_R),
            "g2": (g2_L, g2_R),
            "g3": (g3_L, g3_R),
            "g4": (g4_L, g4_R),
        }

        # 1) Serial baseline (threads=1, parallel=False)
        serial_pafs = {}
        serial_alts = {}
        serial_found = db.scan(
            pool,
            wings,
            "external",
            500,
            200000,
            1,
            self.root,
            baseline=baseline,
            alternatives=serial_alts,
            parallel=False,
            paf_out=serial_pafs,
        )

        # 2) Parallel side-concurrent without chunking (threads=4, high min_bases)
        side_pafs = {}
        side_alts = {}
        side_found = db.scan(
            pool,
            wings,
            "external",
            500,
            200000,
            4,
            self.root,
            baseline=baseline,
            alternatives=side_alts,
            parallel=True,
            paf_out=side_pafs,
        )
        self.assertEqual(side_pafs, serial_pafs)
        self.assertEqual(dict(side_found), dict(serial_found))
        self.assertEqual(side_alts, serial_alts)

        # 3) Parallel side-concurrent + whole-record query chunking (Pass 1 AND Pass 2)
        chunk_pafs = {}
        chunk_alts = {}
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 5000):
            chunk_found = db.scan(
                pool,
                wings,
                "external",
                500,
                200000,
                6,
                self.root,
                baseline=baseline,
                alternatives=chunk_alts,
                parallel=True,
                paf_out=chunk_pafs,
            )
        self.assertEqual(set(chunk_pafs.keys()), set(serial_pafs.keys()))
        for pname, expected_bytes in serial_pafs.items():
            self.assertEqual(chunk_pafs[pname], expected_bytes, f"PAF mismatch in {pname}")
        self.assertEqual(dict(chunk_found), dict(serial_found))
        self.assertEqual(chunk_alts, serial_alts)

        # 4) Full batch_plan comparison: byte-identical bridge-input.json (v2) + plan_winner replay
        ser_dir = self.root / "plan_serial"
        par_dir = self.root / "plan_parallel"
        ser_jobs = [self._write_job(ser_dir, g, *pair) for g, pair in wings.items()]
        par_jobs = [self._write_job(par_dir, g, *pair) for g, pair in wings.items()]

        ser_wins = db.batch_plan(ser_jobs, pool, 500, 200000, 1, ser_dir, baseline=baseline, parallel=False)
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 5000):
            par_wins = db.batch_plan(par_jobs, pool, 500, 200000, 6, par_dir, baseline=baseline, parallel=True)
        self.assertEqual(par_wins, ser_wins)
        self.assertEqual(ser_wins, {"g1", "g2"})

        for g, pair in wings.items():
            ser_json = (ser_dir / g / "bridge-input.json").read_text()
            par_json = (par_dir / g / "bridge-input.json").read_text()
            self.assertEqual(par_json, ser_json, f"bridge-input.json mismatch for {g}")
            parsed = json.loads(par_json)
            self.assertEqual(parsed["schema"], "degap-external-bridge-plan-v2")
            # Verify plan_winner seeks exact original byte offset in `pool`, never a chunk-local offset.
            if g in ser_wins:
                w = db.plan_winner(parsed, pair, 500, 200000)
                self.assertIsNotNone(w)
            else:
                self.assertIsNone(db.plan_winner(parsed, pair, 500, 200000))
        # Verify tandem alternative was preserved on g3
        g3_plan = json.loads((par_dir / "g3" / "bridge-input.json").read_text())
        self.assertEqual(len(g3_plan["tandem_alternatives"]), 1)

    def test_ont_dual_presets_and_one_side_strong_hor_rescue_parity(self):
        """ONT Pass 2 runs map-ont + asm20 concurrently; Pass 2B rescues one_side_strong HOR side."""
        rng = random.Random(20261208)
        # Gap A: ordinary ONT bridge spanning both sides
        a_L, a_R = _dna(rng, 5200), _dna(rng, 5200)
        a_ins = _dna(rng, 1600)
        a_read = a_L + a_ins + a_R

        # Gap B: strong unique L anchor + repetitive-looking far R wing so Pass 1 triggers one_side_strong,
        # and Pass 2B 10 kb window recovers R identically in serial and parallel.
        b_L = _dna(rng, 5500)
        b_R_near = _dna(rng, 5200)
        # Pad R with divergent repeat far from gap
        b_R = b_R_near + ("GTTAC" * 2000)
        b_ins = _dna(rng, 1500)
        # Read covers b_L + b_ins + b_R_near (length > 12000, overhang >= 4500)
        b_read = b_L + b_ins + b_R_near + _dna(rng, 800)

        # Gap C: repeated wing (identical copy to test exact tie stability)
        c_L, c_R = _dna(rng, 4800), _dna(rng, 4800)
        c_read = db.rc(c_L + _dna(rng, 1200) + c_R)

        pool = self.root / "ont_reads.fa"
        pool.write_text(
            f">ont_a1\n{a_read}\n"
            f">ont_b1\n{b_read}\n"
            f">ont_c1\n{c_read}\n"
            f">ont_a2\n{db.rc(a_read)}\n"
            f">ont_noise\n{_dna(rng, 4000)}\n"
        )
        wings = {"gA": (a_L, a_R), "gB": (b_L, b_R), "gC": (c_L, c_R)}

        ser_pafs = {}
        ser_found = db.scan(pool, wings, "ont", 500, 200000, 1, self.root, parallel=False, paf_out=ser_pafs)
        # Confirm ONT Pass 2 produced both map-ont and asm20 PAFs for L and R
        for expected in (
            "screen_L.paf",
            "screen_R.paf",
            "align_map-ont_L.paf",
            "align_map-ont_R.paf",
            "align_asm20_L.paf",
            "align_asm20_R.paf",
        ):
            self.assertIn(expected, ser_pafs)

        # Parallel with 4 threads + Pass 2 whole-record chunking on dual.fa
        par_pafs = {}
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 5000), patch.object(
            db, "QUERY_CHUNK_READ_MIN_MEAN_BP", 1000
        ):
            par_found = db.scan(pool, wings, "ont", 500, 200000, 4, self.root, parallel=True, paf_out=par_pafs)

        self.assertEqual(set(par_pafs.keys()), set(ser_pafs.keys()))
        for pname, expected_bytes in ser_pafs.items():
            self.assertEqual(par_pafs[pname], expected_bytes, f"ONT PAF mismatch in {pname}")
        self.assertEqual(dict(par_found), dict(ser_found))
        self.assertTrue(par_found["gA"])
        self.assertTrue(par_found["gB"])
        self.assertTrue(par_found["gC"])

    def test_dual_side_pass2b_one_side_strong_hor_rescue_and_repeated_wings_parity(self):
        """Force both align_10k_L.paf and align_10k_R.paf via one_side_strong + repeated wings ties."""
        rng = random.Random(42)
        # Gap 1: strong L + far-duplicated R (triggers align_10k_R.paf rescue)
        inner1, mid1, dupR, extraR = _dna(rng, 5500), _dna(rng, 5000), _dna(rng, 14000), _dna(rng, 13000)
        L1, R1 = _dna(rng, 5500), inner1 + mid1 + dupR
        L2, R2 = _dna(rng, 5500), dupR + extraR
        read_g1 = L1 + _dna(rng, 1000) + inner1 + mid1 + dupR + extraR

        # Gap 3: strong R + far-duplicated L (triggers align_10k_L.paf rescue)
        inner3, mid3, dupL, extraL = _dna(rng, 5500), _dna(rng, 5000), _dna(rng, 14000), _dna(rng, 13000)
        L3, R3 = dupL + mid3 + inner3, _dna(rng, 5500)
        L4, R4 = extraL + dupL, _dna(rng, 5500)
        read_g3 = extraL + dupL + mid3 + inner3 + _dna(rng, 1000) + R3

        # Gap 5 & Gap 6: identical repeated wings (exact tie stability)
        rep_L, rep_R = _dna(rng, 4500), _dna(rng, 4500)
        rep_read = rep_L + _dna(rng, 1000) + rep_R

        pool = self.root / "hor_and_rep.fa"
        pool.write_text(
            f">r1\n{read_g1}\n"
            f">r3\n{read_g3}\n"
            f">r_rep\n{rep_read}\n"
        )
        wings = {
            "g1": (L1, R1),
            "g2": (L2, R2),
            "g3": (L3, R3),
            "g4": (L4, R4),
            "g5": (rep_L, rep_R),
            "g6": (rep_L, rep_R),
        }

        ser_pafs = {}
        ser_found = db.scan(pool, wings, "ont", 500, 200000, 1, self.root, parallel=False, paf_out=ser_pafs)
        self.assertIn("align_10k_L.paf", ser_pafs)
        self.assertIn("align_10k_R.paf", ser_pafs)
        self.assertEqual(len(ser_found["g1"]), 1)
        self.assertEqual(len(ser_found["g3"]), 1)

        par_pafs = {}
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 5000), patch.object(
            db, "QUERY_CHUNK_READ_MIN_MEAN_BP", 1000
        ):
            par_found = db.scan(pool, wings, "ont", 500, 200000, 4, self.root, parallel=True, paf_out=par_pafs)

        self.assertEqual(set(par_pafs.keys()), set(ser_pafs.keys()))
        for pname, expected_bytes in ser_pafs.items():
            self.assertEqual(par_pafs[pname], expected_bytes, f"Pass 2B / tie PAF mismatch in {pname}")
        self.assertEqual(dict(par_found), dict(ser_found))

    def test_concurrent_hifi_and_ont_batch_read_plan_and_skip_gaps_parity(self):
        """External skip_gaps finalized first; concurrent HiFi + ONT batch_read_plan matches serial byte-for-byte."""
        rng = random.Random(20261209)
        g1_L, g1_R = _dna(rng, 4600), _dna(rng, 4600)
        g1_ins = _dna(rng, 1800)
        g2_L, g2_R = _dna(rng, 4600), _dna(rng, 4600)
        g2_ins = _dna(rng, 2100)
        g3_L, g3_R = _dna(rng, 4600), _dna(rng, 4600)  # skipped (external winner)
        g4_L, g4_R = _dna(rng, 4600), _dna(rng, 4600)  # no hits (negative evidence)

        # Baseline for locus_census on g2 (certify_locus=True)
        baseline = self.root / "baseline.fa"
        prefix = "A" * 50
        baseline.write_text(
            f">chr1\n{prefix}{g2_L}{'N'*100}{g2_R}\n"
            f">chr2\n{g1_L}{'N'*100}{g1_R}\n"
            f">chr3\n{g3_L}{'N'*100}{g3_R}\n"
            f">chr4\n{g4_L}{'N'*100}{g4_R}\n"
        )

        preproc = self.root / "preproc"
        pr_dir = preproc / "processed_reads"
        pr_dir.mkdir(parents=True)

        # HiFi pool: spanning reads for g1, g2 + polishing reads for g1, g2
        hifi_fa = pr_dir / "hifi_reads.fa"
        hifi_fa.write_text(
            f">hf_g1_1\n{g1_L + g1_ins + g1_R}\n"
            f">hf_g2_1\n{g2_L + g2_ins + g2_R}\n"
            f">hf_g2_2\n{db.rc(g2_L + g2_ins + g2_R)}\n"
            f">hf_g3_ignored\n{g3_L + _dna(rng, 1000) + g3_R}\n"
            f">hf_pol_1\n{g1_L[-600:] + g1_ins + g1_R[:600]}\n"
        )

        # ONT pool: spanning reads (noisy) + polishing reads
        noisy_g1 = list(g1_ins)
        noisy_g1[300] = "C" if noisy_g1[300] != "C" else "G"
        ont_fa = pr_dir / "ont_reads.fa"
        ont_fa.write_text(
            f">ont_g1_1\n{g1_L + ''.join(noisy_g1) + g1_R}\n"
            f">ont_g2_1\n{g2_L + g2_ins + g2_R}\n"
            f">ont_pol_1\n{g2_L[-600:] + g2_ins + g2_R[:600]}\n"
        )

        g2_info = {"start": len(prefix) + len(g2_L) + 1, "end": len(prefix) + len(g2_L) + 100}

        def build_jobs(base_dir):
            return [
                self._write_job(base_dir, "g1", g1_L, g1_R),
                self._write_job(
                    base_dir,
                    "g2",
                    g2_L,
                    g2_R,
                    extra={"chromosome": "chr1", "gap_info": g2_info, "certify_locus": True},
                ),
                self._write_job(base_dir, "g3", g3_L, g3_R),
                self._write_job(base_dir, "g4", g4_L, g4_R),
            ]

        ser_dir = self.root / "rplan_ser"
        par_dir = self.root / "rplan_par"
        ser_jobs = build_jobs(ser_dir)
        par_jobs = build_jobs(par_dir)

        # Track that HiFi and ONT actually run concurrently in parallel mode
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

        db.batch_read_plan(
            ser_jobs, preproc, 500, 200000, 1, ser_dir, skip_gaps={"g3"}, baseline=baseline, parallel=False
        )
        with patch.object(db, "scan", side_effect=traced_scan):
            db.batch_read_plan(
                par_jobs, preproc, 500, 200000, 6, par_dir, skip_gaps={"g3"}, baseline=baseline, parallel=True
            )

        self.assertEqual(max_active_libs, 2, "HiFi and ONT libraries should scan concurrently")

        for g in ("g1", "g2", "g3", "g4"):
            ser_text = (ser_dir / g / "read-bridge-plan.json").read_text()
            par_text = (par_dir / g / "read-bridge-plan.json").read_text()
            self.assertEqual(par_text, ser_text, f"read-bridge-plan.json mismatch for {g}")
            parsed = json.loads(par_text)
            if g == "g3":
                self.assertEqual(parsed["candidates"], [])
            if g == "g4":
                self.assertEqual(parsed["candidates"], [])
                self.assertEqual(parsed["polishing_reads"], [])
            if g == "g2":
                self.assertIn("locus_census", parsed)
            # Verify every candidate and polishing pointer seeks cleanly in original pool FASTAs
            pool_map = {"hifi": hifi_fa, "ont": ont_fa}
            for cand in parsed["candidates"]:
                seq = db._seek_record(
                    pool_map[cand["platform"]],
                    cand["record_offset"],
                    cand["id"],
                    cand["molecule_sha256"],
                )
                self.assertEqual(len(seq), cand["molecule_length"])
            for ptr in parsed["polishing_reads"]:
                db._seek_record(
                    pool_map[ptr["platform"]],
                    ptr["record_offset"],
                    ptr["id"],
                    ptr["sha256"],
                )

    def test_duplicate_molecule_id_error_all_paths(self):
        """Duplicate molecule IDs must fail on hit, no-hit, and chunked paths."""
        rng = random.Random(20261210)
        wL, wR = _dna(rng, 4200), _dna(rng, 4200)
        wings = {"g1": (wL, wR)}

        # Case 1: no-hit pool with duplicate ID (unchunked and chunked)
        no_hit_dup = self.root / "dup_nohit.fa"
        no_hit_dup.write_text(f">dup\n{_dna(rng, 3000)}\n>other\n{_dna(rng, 3000)}\n>dup\n{_dna(rng, 3000)}\n")
        for par, min_b in ((False, 2_000_000), (True, 2_000_000), (True, 1000)):
            with patch.object(db, "QUERY_CHUNK_MIN_BASES", min_b):
                with self.assertRaisesRegex(ValueError, "Duplicate bridge molecule ID: dup"):
                    db.scan(no_hit_dup, wings, "external", 500, 200000, 4, self.root, parallel=par)

        # Case 2: hit pool with duplicate ID (chunked)
        hit_dup = self.root / "dup_hit.fa"
        hit_dup.write_text(
            f">span\n{wL + _dna(rng, 1000) + wR}\n>span\n{wL + _dna(rng, 1000) + wR}\n"
        )
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000):
            with self.assertRaisesRegex(ValueError, "Duplicate bridge molecule ID: span"):
                db.scan(hit_dup, wings, "external", 500, 200000, 4, self.root, parallel=True)

    def test_whole_record_chunking_guardrails_and_lpt_balance(self):
        """Never slice a record; disable chunking if target exceeds single-part cap; LPT balances uneven contigs."""
        rng = random.Random(20261211)
        # 1) LPT bin packing places uneven giant + small records cleanly without slicing
        lengths = [100_000, 90_000, 80_000, 20_000, 15_000, 10_000]
        bins = db._assign_lpt_bins(lengths, 3)
        loads = [0, 0, 0]
        for l, b in zip(lengths, bins):
            loads[b] += l
        self.assertEqual(sorted(loads), [100_000, 105_000, 110_000])

        # 2) Single giant record returns None (never sliced!)
        single_fa = self.root / "single_giant.fa"
        single_fa.write_text(f">only_one\n{_dna(rng, 12000)}\n")
        plan = db._plan_whole_record_chunks_from_fasta(
            single_fa, max_chunks=4, min_bases=1000, tmp_dir=self.root, prefix="t"
        )
        self.assertIsNone(plan)

        # 3) Multi-record chunking preserves every record intact and strictly ascending ordinals per chunk
        multi_fa = self.root / "multi.fa"
        seqs = {f"r{i}": _dna(rng, n) for i, n in enumerate([6000, 1000, 5000, 2000, 4000, 1500])}
        multi_fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        plan = db._plan_whole_record_chunks_from_fasta(
            multi_fa, max_chunks=3, min_bases=1000, tmp_dir=self.root, prefix="m"
        )
        self.assertIsNotNone(plan)
        self.assertEqual(len(plan["chunk_paths"]), 3)
        seen_back = {}
        for cpath in plan["chunk_paths"]:
            ords = []
            for name, seq in db.fasta(cpath):
                self.assertNotIn(name, seen_back)
                seen_back[name] = seq
                ords.append(plan["name_to_ordinal"][name])
            self.assertEqual(ords, sorted(ords), "Chunk records must stay in ascending original ordinal order")
        self.assertEqual(seen_back, seqs)

        # 4) Single-part target guardrail disables chunking when target exceeds SINGLE_PART_TARGET_MAX_BASES
        wL, wR = _dna(rng, 4200), _dna(rng, 4200)
        pool = self.root / "guard_pool.fa"
        pool.write_text(f">q0\n{wL + _dna(rng, 800) + wR}\n>q1\n{wL + _dna(rng, 900) + wR}\n")
        with patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000), patch.object(
            db, "SINGLE_PART_TARGET_MAX_BASES", 100
        ), patch.object(db, "_plan_whole_record_chunks_from_fasta") as mock_plan:
            res = db.scan(pool, {"g": (wL, wR)}, "external", 500, 200000, 4, self.root, parallel=True)
            mock_plan.assert_not_called()
            self.assertEqual(len(res["g"]), 2)

        # 5) Non-monotonic chunk PAF triggers safety error
        bad_paf = self.root / "bad.paf"
        bad_paf.write_text("r2\t10\t0\t10\t+\tw0L\t10\t0\t10\t10\t10\t60\nr0\t10\t0\t10\t+\tw0L\t10\t0\t10\t10\t10\t60\n")
        with self.assertRaisesRegex(RuntimeError, "Non-monotonic"):
            db._merge_chunk_pafs([bad_paf], self.root / "merged_bad.paf", plan["name_to_ordinal"])

    def test_thread_budget_never_oversubscribed(self):
        """Concurrent minimap2 active -t sum must never exceed the configured thread budget."""
        rng = random.Random(20261212)
        wL, wR = _dna(rng, 4400), _dna(rng, 4400)
        pool = self.root / "budget_pool.fa"
        pool.write_text(
            "".join(f">q{i}\n{wL + _dna(rng, 900 + i * 50) + wR}\n" for i in range(4))
        )
        real_run = subprocess.run

        for budget in (1, 2, 3, 4, 6):
            active_threads = 0
            peak_threads = 0
            lock = threading.Lock()

            def tracked_run(cmd, *args, **kwargs):
                nonlocal active_threads, peak_threads
                t_idx = cmd.index("-t")
                t_val = int(cmd[t_idx + 1])
                with lock:
                    active_threads += t_val
                    peak_threads = max(peak_threads, active_threads)
                try:
                    time.sleep(0.03)
                    return real_run(cmd, *args, **kwargs)
                finally:
                    with lock:
                        active_threads -= t_val

            with patch.object(db.subprocess, "run", side_effect=tracked_run), patch.object(
                db, "QUERY_CHUNK_MIN_BASES", 5000
            ):
                db.scan(pool, {"g": (wL, wR)}, "ont", 500, 200000, budget, self.root, parallel=True)
            self.assertLessEqual(
                peak_threads,
                budget,
                f"Oversubscribed threads in scan: peak={peak_threads} > budget={budget}",
            )

        # Also verify concurrent HiFi + ONT scan_libraries never oversubscribes total threads.
        pool2 = self.root / "budget_pool2.fa"
        pool2.write_bytes(pool.read_bytes())
        for budget in (1, 2, 3, 4, 6):
            active_threads = 0
            peak_threads = 0
            lock = threading.Lock()

            def tracked_lib_run(cmd, *args, **kwargs):
                nonlocal active_threads, peak_threads
                t_idx = cmd.index("-t")
                t_val = int(cmd[t_idx + 1])
                with lock:
                    active_threads += t_val
                    peak_threads = max(peak_threads, active_threads)
                try:
                    time.sleep(0.03)
                    return real_run(cmd, *args, **kwargs)
                finally:
                    with lock:
                        active_threads -= t_val

            with patch.object(db.subprocess, "run", side_effect=tracked_lib_run):
                db.scan_libraries(
                    [("hifi", pool), ("ont", pool2)],
                    {"g": (wL, wR)},
                    500,
                    200000,
                    budget,
                    self.root,
                    parallel=True,
                )
            self.assertLessEqual(
                peak_threads,
                budget,
                f"Oversubscribed threads in scan_libraries: peak={peak_threads} > budget={budget}",
            )

    def test_broker_grant_queue_retry_and_parity(self):
        """When CGAT_RESOURCE_BROKER is set, each minimap2 wave acquires/starts/finishes a lease and honors granted CPU."""
        rng = random.Random(20261213)
        wL, wR = _dna(rng, 4500), _dna(rng, 4500)
        pool = self.root / "broker_pool.fa"
        pool.write_text(f">m1\n{wL + _dna(rng, 1000) + wR}\n>m2\n{db.rc(wL + _dna(rng, 1100) + wR)}\n")
        wings = {"g1": (wL, wR)}

        serial_pafs = {}
        serial_found = db.scan(pool, wings, "external", 500, 200000, 1, self.root, parallel=False, paf_out=serial_pafs)

        sock_path = self.root / "broker.sock"
        recorded_t = []
        real_popen = subprocess.Popen

        def spy_popen(cmd, *args, **kwargs):
            t_idx = cmd.index("-t")
            recorded_t.append(int(cmd[t_idx + 1]))
            return real_popen(cmd, *args, **kwargs)

        with _MockResourceBroker(sock_path, token="tok-abc", grant_cpu=1, queue_first_n=2) as broker:
            env_patch = {
                "CGAT_RESOURCE_BROKER": str(sock_path),
                "CGAT_RESOURCE_TOKEN": "tok-abc",
                "CGAT_RESOURCE_SCOPE": "gap.degap:test123",
            }
            broker_pafs = {}
            with patch.dict(os.environ, env_patch, clear=False), patch.object(
                db.subprocess, "Popen", side_effect=spy_popen
            ):
                broker_found = db.scan(
                    pool, wings, "external", 500, 200000, 4, self.root, parallel=True, paf_out=broker_pafs
                )

            # Verify parity
            self.assertEqual(broker_pafs, serial_pafs)
            self.assertEqual(dict(broker_found), dict(serial_found))
            # Verify protocol lifecycle: 2 queued + 4 granted = 6 requests, 4 started, 4 finished
            self.assertEqual(len(broker.requests), 6)
            self.assertEqual(len(broker.started_msgs), 4)
            self.assertEqual(len(broker.finished_msgs), 4)
            # Broker capped grant at cpu=1 even though desired_cpu was 2
            self.assertTrue(recorded_t and all(t == 1 for t in recorded_t))
            for req in broker.requests:
                self.assertEqual(req["scope"], "gap.degap:test123")
                self.assertEqual(req["stage"], "minimap2")
                self.assertEqual(req["min_cpu"], 1)
                self.assertGreaterEqual(req["peak_bytes"], 256 * 1024 * 1024)
            for st in broker.started_msgs:
                self.assertIsInstance(st["pid"], int)
                self.assertEqual(st["pgid"], st["pid"])
            for fin in broker.finished_msgs:
                self.assertEqual(fin["exit_status"], "ok")

    def test_broker_fail_closed_when_configured_and_unavailable_or_denied(self):
        """If CGAT_RESOURCE_BROKER is set, unavailable/denied/unsupported/malformed broker MUST fail closed."""
        rng = random.Random(20261214)
        wL, wR = _dna(rng, 4200), _dna(rng, 4200)
        pool = self.root / "fail_pool.fa"
        pool.write_text(f">m1\n{wL + _dna(rng, 900) + wR}\n")
        wings = {"g1": (wL, wR)}

        # 1) Nonexistent socket path -> fail closed (never falls back to subprocess.run!)
        missing_sock = self.root / "does_not_exist.sock"
        with patch.dict(
            os.environ,
            {"CGAT_RESOURCE_BROKER": str(missing_sock), "CGAT_RESOURCE_TOKEN": "tok"},
            clear=False,
        ), patch.object(db.subprocess, "run", side_effect=AssertionError("must not fall back")):
            with self.assertRaises(db.BrokerUnavailableError):
                db.scan(pool, wings, "external", 500, 200000, 2, self.root, parallel=True)

        # 2) Invalid token -> denied -> fail closed
        sock_path = self.root / "deny.sock"
        with _MockResourceBroker(sock_path, token="right-token"):
            with patch.dict(
                os.environ,
                {"CGAT_RESOURCE_BROKER": str(sock_path), "CGAT_RESOURCE_TOKEN": "wrong-token"},
                clear=False,
            ):
                with self.assertRaisesRegex(db.BrokerUnavailableError, "denied"):
                    db.scan(pool, wings, "external", 500, 200000, 2, self.root, parallel=True)

        # 3) Unsupported -> fail closed
        with _MockResourceBroker(sock_path, token="tok", unsupported_reason="exceeds_job_cap"):
            with patch.dict(
                os.environ,
                {"CGAT_RESOURCE_BROKER": str(sock_path), "CGAT_RESOURCE_TOKEN": "tok"},
                clear=False,
            ):
                with self.assertRaisesRegex(db.BrokerUnavailableError, "unsupported"):
                    db.scan(pool, wings, "external", 500, 200000, 2, self.root, parallel=True)

        # 4) Malformed JSON -> fail closed
        with _MockResourceBroker(sock_path, token="tok", malformed_json=True):
            with patch.dict(
                os.environ,
                {"CGAT_RESOURCE_BROKER": str(sock_path), "CGAT_RESOURCE_TOKEN": "tok"},
                clear=False,
            ):
                with self.assertRaisesRegex(db.BrokerUnavailableError, "invalid JSON"):
                    db.scan(pool, wings, "external", 500, 200000, 2, self.root, parallel=True)

        # 5) Broker closes immediately -> fail closed
        with _MockResourceBroker(sock_path, token="tok", close_immediately=True):
            with patch.dict(
                os.environ,
                {"CGAT_RESOURCE_BROKER": str(sock_path), "CGAT_RESOURCE_TOKEN": "tok"},
                clear=False,
            ):
                with self.assertRaises(db.BrokerUnavailableError):
                    db.scan(pool, wings, "external", 500, 200000, 2, self.root, parallel=True)

        # 6) Broker rejects `started` -> reaps process group, sends finished, and raises
        with _MockResourceBroker(sock_path, token="tok", reject_started=True) as broker:
            with patch.dict(
                os.environ,
                {"CGAT_RESOURCE_BROKER": str(sock_path), "CGAT_RESOURCE_TOKEN": "tok"},
                clear=False,
            ):
                with self.assertRaisesRegex(db.BrokerUnavailableError, "started"):
                    db.scan(pool, wings, "external", 500, 200000, 1, self.root, parallel=False)
            self.assertEqual(len(broker.finished_msgs), 1)


if __name__ == "__main__":
    unittest.main()
