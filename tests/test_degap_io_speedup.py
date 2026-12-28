"""Small synthetic parity/operation-count checks. No assembly or genome mapping."""
import copy
import hashlib
import json
import os
from pathlib import Path
import shutil
import shlex
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

BIN = Path(__file__).resolve().parents[1] / "bin"
sys.path.insert(0, str(BIN))
import FamilyTools as tools
import ReadStore
import TelSeekerPart2 as tel
from AutoGapfillerPart1 import ReadsPreprocessor
from AutoGapfillerPart3 import JobExecutor
from FamilyGap import prepare_context


class IoTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        env = patch.dict(os.environ, DEGAP_STRICT_HASH="0", CGAT_STRICT_VERIFY="0")
        env.start()
        self.addCleanup(env.stop)

    def test_ready_count_retries_last_and_clamp(self):
        ready = tel._ReadyCount(self.root / "runtime", initial=7)
        with patch("time.sleep") as sleep:
            self.assertEqual(ready.value, 7)
            self.assertEqual([c.args[0] for c in sleep.call_args_list], [.02, .04, .06, .08])
            with patch.object(Path, "read_text", side_effect=[OSError(), "", " 4\n"]):
                self.assertEqual(ready.value, 4)
            self.assertEqual(ready.value, 4)
            ready.publish(0)
            self.assertEqual(ready.path.read_text(), "1")
            ready.publish(3)
            ready.path.write_text("-1")
            self.assertEqual(ready.value, 1)
            ready.path.write_text("broken")
            self.assertEqual(ready.value, 3)

    def test_gap_inputs_hash_once_and_context_identical(self):
        executor = JobExecutor.__new__(JobExecutor)
        executor.main_output_dir = self.root
        executor.job_config = {}
        pre = ReadsPreprocessor(self.root)
        parent = pre.processed_dir / "hifi_reads.fa"
        parent.write_bytes(b">one\nACGT\n")
        shard = pre.output_dir / "hifi_reads_part" / "one.fa"
        shard.parent.mkdir()
        shard.write_bytes(parent.read_bytes())
        baseline = self.root / "genome.fa"
        baseline.write_bytes(b">chr\nACGT\n")
        cfg = self.root / "02.gap_detection" / "gap_detection_config.json"
        cfg.parent.mkdir()
        cfg.write_text(json.dumps({"genome_file": str(baseline)}))
        base = SimpleNamespace(out=str(pre.output_dir), data_type="hifi", tandem_baseline=baseline,
                               kmer_filter=True, reads_info={"working_hifi": str(parent)})
        expected = prepare_context(copy.copy(base), {})
        alias = self.root / "link.fa"
        alias.symlink_to(parent)
        with patch.object(tools, "_read_hash", wraps=tools._read_hash) as read:
            with tools.run_hashes([*executor._shared_inputs(), alias]) as table:
                self.assertEqual(set(table), set(map(str, [parent, baseline, shard])))
                for _ in range(3):
                    self.assertEqual(prepare_context(copy.copy(base), {}), expected)
            for path in table:
                self.assertEqual(sum(c.args[0] == path for c in read.call_args_list), 1)
        executor.job_config = {"degap_params": {"kmer_mode": "off"}}
        self.assertNotIn(shard, list(executor._shared_inputs()))

    def test_private_manifest_crosses_bash_and_fails_closed(self):
        path = self.root / "pool.fa"
        path.write_bytes(b">read\nAAAA\n")
        probe = """import sys, FamilyTools as h
h.load_gap_hashes()
from unittest.mock import patch
with patch.object(h, '_read_hash', wraps=h._read_hash) as read:
    print(h.content_hash(sys.argv[1]), read.call_count)
"""
        with tools.run_hashes([path]) as table, tools.gap_hash_manifest(table) as manifest:
            fd, checksum = manifest
            self.assertEqual(os.fstat(fd).st_nlink, 0)
            self.assertEqual(os.fstat(fd).st_mode & 0o777, 0o400)
            for check, strict, reads in [(checksum, "0", 0), ("0" * 64, "0", 1), (checksum, "1", 1)]:
                env = dict(os.environ, PYTHONPATH=str(BIN), DEGAP_STRICT_HASH=strict)
                fds = tools.gap_hash_env(env, (fd, check))
                result = subprocess.check_output(["bash", "-c", '"$@"', "probe", sys.executable, "-c", probe, path],
                                                 text=True, env=env, pass_fds=fds)
                self.assertEqual(result.strip(), f"{hashlib.sha256(path.read_bytes()).hexdigest()} {reads}")
        with self.assertRaises(OSError):
            os.fstat(fd)

    def test_real_gap_launcher_shares_one_read_only_descriptor(self):
        pool = ReadsPreprocessor(self.root).processed_dir / "hifi_reads.fa"
        pool.write_text(">read\nACGT\n")
        jobs = []
        probe = """import FamilyTools as h
from pathlib import Path
from unittest.mock import patch
h.load_gap_hashes()
with patch.object(h, '_read_hash', side_effect=AssertionError('rehashed')):
    print(h.content_hash('../../01.reads_preprocessor/processed_reads/hifi_reads.fa'))
Path('process.log').write_text('GAP can be closed!')
Path('fixture.final.fa').write_text('>synthetic\\nACGT\\n')
"""
        for idx in range(2):
            work = self.root / "03.gap_filling" / str(idx)
            work.mkdir(parents=True)
            (work / "run.sh").write_text(shlex.join([sys.executable, "-c", probe]))
            jobs.append(dict(job_name=work.name, job_dir=str(work), chromosome="chr", gap_id=idx, direction="left"))
        (work.parent / "job_manager_config.json").write_text(json.dumps({"jobs": jobs}))
        with patch("AutoGapfillerPart3.GapFillingAnalyzer"), patch.dict(os.environ, PYTHONPATH=str(BIN)):
            result = JobExecutor(self.root, workers=2, total_cpu=2).execute_jobs()
        self.assertEqual(result["completed"], 2)
        for job in jobs:
            stdout = Path(job["job_dir"], "run.stdout.log").read_text().strip()
            self.assertEqual(stdout, hashlib.sha256(pool.read_bytes()).hexdigest())

    def test_replacement_retarget_and_strict_force_bytes(self):
        path = self.root / "reads.fa"
        path.write_bytes(b"A" * (1 << 20))
        link = self.root / "alias"
        link.symlink_to(path)
        old = path.stat()
        with tools.run_hashes([link]), patch.object(tools, "_read_hash", wraps=tools._read_hash) as read:
            self.assertEqual(tools.content_hash(link), hashlib.sha256(path.read_bytes()).hexdigest())
            self.assertEqual(read.call_count, 0)
            with patch.dict(os.environ, DEGAP_STRICT_HASH="1"):
                tools.content_hash(path)
            self.assertEqual(read.call_count, 1)
            other = self.root / "new"
            other.write_bytes(b"T" * old.st_size)
            os.utime(other, ns=(old.st_atime_ns, old.st_mtime_ns))
            other.replace(path)
            self.assertEqual(tools.content_hash(link), hashlib.sha256(path.read_bytes()).hexdigest())
            other.write_bytes(b"different target")
            link.unlink()
            link.symlink_to(other)
            self.assertEqual(tools.content_hash(link), hashlib.sha256(other.read_bytes()).hexdigest())
            self.assertEqual(read.call_count, 3)

    def test_forked_ends_only_use_coordinator_hashes(self):
        paths = [self.root / "chr.L", self.root / "chr.R"]
        for path in paths:
            path.mkdir()
        for name in ("source.genome.fa", "telo.reads.fa"):
            (self.root / name).write_text(">seq\nACG\n")
            for path in paths:
                (path / name).symlink_to(self.root / name)
        with tools.run_hashes(tel._end_inputs(paths)) as table:
            self.assertEqual(len(table), 2)
            with patch.object(tools, "_read_hash", side_effect=AssertionError("worker rehashed")):
                result = tel._map_ends(tools.content_hash, [(p / "telo.reads.fa",) for p in paths], 2, 2)
            self.assertEqual(result, [hashlib.sha256(b">seq\nACG\n").hexdigest()] * 2)

    def test_lazy_end_indexes_shared_by_round_copies(self):
        processed = self.root / "processed_reads"
        processed.mkdir()
        for label in ("HiFi", "ONT"):
            (self.root / (label + ".reads.stat")).write_text("SeedLength\t10\nMaxLength\t4\n")
            (processed / (label.lower() + "_reads.fa")).write_text(">read\nACGT\n")
        with patch.object(ReadStore, "FaiReadStore", wraps=ReadStore.FaiReadStore) as opened:
            base = tel.prepare_base_object("chr.R", self.root, self.root, 4, 41, 1, 500)
            self.addCleanup(base.close_indexes)
            self.assertEqual(opened.call_count, 0)
            self.assertEqual(str(copy.copy(base).readsDict["read"].seq), "ACGT")
            self.assertIs(copy.copy(base).readsDict, base.readsDict)
            self.assertEqual(opened.call_count, 1)
            self.assertEqual(len(base.ont_readsDict), 1)
            self.assertEqual(opened.call_count, 2)

    def test_lazy_index_rejects_changed_fai_before_first_lookup(self):
        fa = self.root / "reads.fa"
        fa.write_text(">a\nAA\n")
        with ReadStore.FaiReadStore(fa, directory=self.root):
            pass
        handle = ReadStore.LazyReadIndex(fa, self.root)
        self.addCleanup(handle.close)
        Path(str(fa) + ".fai").unlink()
        with self.assertRaises(ReadStore.ReadStoreIntegrityError):
            handle.get()

    def test_large_canonical_fast_path_and_omitted_interior_row(self):
        pre = ReadsPreprocessor(self.root)
        fa = pre.processed_dir / "hifi_reads.fa"
        fa.write_text("".join(f">r{i}\nACGT\n" for i in range(20)))
        with ReadStore.FaiReadStore(fa, directory=pre.processed_dir):
            pass
        with patch.object(ReadStore, "_FULL_FAI_VALIDATE_MAX_BYTES", 1):
            with patch.object(ReadStore, "_scan", side_effect=AssertionError("redundant parent scan")):
                self.assertEqual(pre._generate_stats(fa, "HiFi")["Number"], 20)
            index = Path(str(fa) + ".fai")
            lines = index.read_text().splitlines(True)
            del lines[10]  # Still passes head/tail samples and basic offset arithmetic.
            index.write_text("".join(lines))
            stat = pre.output_dir / "HiFi.reads.stat"
            before = stat.read_bytes()
            with self.assertRaises(ReadStore.ReadStoreIntegrityError):
                pre._generate_stats(fa, "HiFi")
            self.assertEqual(stat.read_bytes(), before)

    def test_cold_fai_stats_and_both_legacy_serializations(self):
        pre = ReadsPreprocessor(self.root)
        fa = pre.processed_dir / "hifi_reads.fa"
        fa.write_text(">a\nAC\n>b\nA\n>c\nC\n>d\nG\n")
        with ReadStore.FaiReadStore(fa, directory=pre.processed_dir):
            pass
        with patch.object(subprocess, "run", side_effect=AssertionError("redundant seqkit")), \
             patch.object(ReadStore, "_scan", side_effect=AssertionError("redundant scan")):
            stats = pre._generate_stats(fa, "HiFi")
        self.assertEqual(stats["MeanLength"], 1.3)  # seqkit stats -T: 4  5  1  1.3  2
        self.assertEqual((pre.output_dir / "HiFi.reads.stat").read_bytes(),
                         b"Number\t4\nTolalLenth\t5\nMinLength\t1\nMeanLength\t1.3\nMaxLength\t2\nSeedLength\t3\n")
        fa.write_text(">a\n" + "A" * 20 + "\n" + "".join(f">r{i}\nT\n" for i in range(19)))
        Path(str(fa) + ".fai").unlink()
        stat = self.root / "ONT.reads.stat"
        ReadStore.write_parent_stats(stat, ReadStore.fasta_stats(fa), standalone=True)
        self.assertEqual(stat.read_bytes(), b"Number\t20\nTolalLenth\t39\nMaxLength\t20\nMeanLength\t2\nSeedLength\t30\n")

    def test_load_gap_hashes_tolerates_nfs_nlink_acl_and_closes_verified_fd(self):
        pool = self.root / "pool.fa"
        pool.write_bytes(b">read\nACGT\n")
        with tools.run_hashes([pool]) as table:
            data = json.dumps(dict(table), separators=(",", ":")).encode()
        checksum = hashlib.sha256(data).hexdigest()
        manifest_path = self.root / "nfs_silly_rename.json"
        manifest_path.write_bytes(data)
        manifest_path.chmod(0o644)  # non-0400 mode + st_nlink == 1 (NFS/ACL)
        probe = """import os, sys, FamilyTools as h
fd = int(os.environ['_DEGAP_RUN_HASH_FD'].split(':', 1)[0])
h.load_gap_hashes()
try:
    os.fstat(fd)
    closed = 0
except OSError:
    closed = 1
from unittest.mock import patch
with patch.object(h, '_read_hash', wraps=h._read_hash) as read:
    print(h.content_hash(sys.argv[1]), read.call_count, closed)
"""
        with manifest_path.open("rb") as ro:
            env = dict(os.environ, PYTHONPATH=str(BIN), DEGAP_STRICT_HASH="0")
            fds = tools.gap_hash_env(env, (ro.fileno(), checksum))
            out = subprocess.check_output(
                [sys.executable, "-c", probe, str(pool)], text=True, env=env, pass_fds=fds
            ).strip()
            self.assertEqual(out, f"{hashlib.sha256(pool.read_bytes()).hexdigest()} 0 1")
        with manifest_path.open("r+b") as rw:
            env = dict(os.environ, PYTHONPATH=str(BIN), DEGAP_STRICT_HASH="0")
            fds = tools.gap_hash_env(env, (rw.fileno(), checksum))
            out = subprocess.check_output(
                [sys.executable, "-c", probe, str(pool)], text=True, env=env, pass_fds=fds
            ).strip()
            self.assertEqual(out, f"{hashlib.sha256(pool.read_bytes()).hexdigest()} 1 0")

    def test_telomere_final_cleanup_does_not_open_or_crash_lazy_indexes(self):
        processed = self.root / "processed_reads"
        processed.mkdir()
        (self.root / "HiFi.reads.stat").write_text("SeedLength\t10\nMaxLength\t4\n")
        (processed / "hifi_reads.fa").write_text(">read\nACGT\n")
        ext = tel.TelomereExtender.__new__(tel.TelomereExtender)
        ext.chr_end = "chr.R"
        with patch.object(ReadStore, "FaiReadStore", wraps=ReadStore.FaiReadStore) as opened:
            ext.base = tel.prepare_base_object("chr.R", self.root, self.root, 4, 41, 1, 500)
            ext._final_cleanup()
            self.assertEqual(opened.call_count, 0)
            # Also safe after opening an index
            self.assertEqual(len(ext.base.readsDict), 1)
            self.assertEqual(opened.call_count, 1)
            ext._final_cleanup()
            self.assertIsNone(ext.base._primary._store)

    @unittest.skipUnless(shutil.which("seqkit"), "optional tiny native stats oracle")
    def test_mean_matches_seqkit_tsv(self):
        fa = self.root / "reads.fa"
        for total, n in ((5, 4), (23, 20), (39, 20), (31, 3), (101, 1), (0, 1)):
            with self.subTest(total=total, n=n):
                fa.write_text(">a\n" + "A" * (total - n + 1) + "\n" + "".join(f">r{i}\nT\n" for i in range(n-1)))
                line = subprocess.check_output(["seqkit", "stats", fa, "-T"], text=True).splitlines()[1]
                actual = ReadStore.write_parent_stats(self.root / "test.stat", ReadStore.fasta_stats(fa))
                self.assertEqual(list(actual.values())[:-1], list(map(float, line.split("\t")[3:8])))
