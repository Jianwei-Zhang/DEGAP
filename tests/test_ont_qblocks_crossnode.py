"""Small cross-mount, integrity and deterministic ordering fixtures for ONT caches."""
from contextlib import contextmanager, ExitStack
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import stat
import sys
import tempfile
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import FamilyTools
import ONTAssemblyReads as ont
from ExtensionFamilies import fingerprint


@contextmanager
def mount(dev):
    """Model a consistent device number within a node, including /proc fd checks."""
    def on_node(fn):
        def changed(*args, **kwargs):
            st = fn(*args, **kwargs)
            fields = list(st)
            fields[stat.ST_DEV] = dev
            return os.stat_result(fields, {k: getattr(st, k) for k in ("st_atime_ns", "st_mtime_ns", "st_ctime_ns")})
        return changed

    with ExitStack() as stack:
        for name in ("stat", "fstat", "lstat"):
            stack.enter_context(patch.object(os, name, on_node(getattr(os, name))))
        yield


class CrossNodeTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.cache = self.root / "cache"
        self.plain = self.root / "reads.fq"
        self.plain.write_text("".join(f"@r{i}\nACGT\n+\n{i:04}\n" for i in range(37)))
        self.gz = self.root / "reads.fq.gz"
        self.gz.write_bytes(gzip.compress(self.plain.read_bytes()))
        self.wf = self.root / "working.fa"
        self.wf.write_text(">r2\nACGT\n>r4\nACGT\n")
        self.selected = self.root / "selected.fa"
        self.selected.write_text(">r2\nACGT\n")
        self.out = self.root / "out.fq"
        env = patch.dict(os.environ, CGAT_STRICT_VERIFY="0")
        env.start()
        self.addCleanup(env.stop)

    def test_device_only_change_hits_all_backends_without_rebuild(self):
        for lookup, path in ((ont._qblocks_lookup, self.gz), (ont._offset_index_lookup, self.plain),
                             (ont._full_index_lookup, self.gz), (ont._streaming_quality_lookup, self.gz)):
            cache = self.root / lookup.__name__
            with self.subTest(backend=lookup.__name__), mount(58):
                contract = ont.source_contract(path)
                self.assertEqual(set(contract[0]["stat"]), {"size", "mtime_ns", "ctime_ns", "ino"})
                self.assertEqual(FamilyTools.file_stat_identity(path)["dev"], 58)
                expected = lookup(["r2"], contract, cache)
                receipt, = cache.glob("*.json")
                self.assertNotIn('"dev"', receipt.read_text())
                saved = json.loads(receipt.read_text())
                for st in [saved["sources"][0]["stat"], *saved["source_stats"], saved["db_stat"], saved.get("bin_stat", {})]:
                    st["dev"] = 58
                receipt.write_text(json.dumps(saved))
            with mount(59), patch.object(ont, "_open_staging_dir", side_effect=AssertionError("rebuilt")):
                self.assertEqual(ont.source_contract(path), contract)
                self.assertEqual(lookup(["r2"], contract, cache), expected)
                self.assertEqual(lookup(["r2"], saved["sources"], cache), expected)
                self.assertEqual(saved["sources"][0]["stat"]["dev"], 58)
                if lookup is ont._full_index_lookup:
                    self.assertTrue(ont._quality_index(saved["sources"], cache).is_file())

    def test_subset_cross_node_hit_no_full_scan_then_stream_only_misses(self):
        with patch.object(FamilyTools, "_STAT_FINGERPRINT_MIN_BYTES", 1), patch.object(ont, "FULL_INDEX_MAX_BYTES", 0):
            with mount(58):
                contract = ont.source_contract(self.gz)
                base = SimpleNamespace(ont_quality_sources=contract, ont_quality_cache=self.cache,
                                       reads_info={"working_ont": self.wf}, thread=3)
                with patch.object(ont, "_open_fastq_binary", wraps=ont._open_fastq_binary) as opened:
                    ont.prepare_ont_fastq(self.selected, base, self.out)
                    opened.assert_called_once_with(str(self.gz), threads=3)
                receipt, = self.cache.glob("*.qblocks.json")
                self.assertNotIn('"dev"', receipt.read_text())
                self.assertEqual(json.loads(receipt.read_text())["reads"], 2)
            with mount(59), patch.object(ont, "_build_qblocks_sidecar", side_effect=AssertionError("rebuilt")), \
                    patch.object(ont, "_fd_sha256", side_effect=AssertionError("full sidecar scan")), \
                    patch.object(FamilyTools, "_read_hash", side_effect=AssertionError("full source scan")):
                with patch.object(ont, "_open_fastq_binary", side_effect=AssertionError("reopened source")):
                    ont.prepare_ont_fastq(self.selected, base, self.out)
                self.selected.write_text(">r5\nACGT\n>r2\nACGT\n")
                with patch.object(ont, "_stream_missing_reads", wraps=ont._stream_missing_reads) as fallback:
                    ont.prepare_ont_fastq(self.selected, base, self.out, threads=2)
                    fallback.assert_called_once_with(contract, ["r5"], threads=2)
                self.assertEqual(self.out.read_text(), "@r5\nACGT\n+\n0005\n@r2\nACGT\n+\n0002\n")

    def test_old_device_key_adopted_once_without_rewriting_artifacts(self):
        contract = ont.source_contract(self.gz)

        def lookup():
            return ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=self.wf)

        expected = lookup()
        receipt, = self.cache.glob("*.qblocks.json")
        saved = json.loads(receipt.read_text())
        for st in [saved["sources"][0]["stat"], *saved["source_stats"], saved["working_fasta"]["stat"]]:
            st["dev"] = 58
        key = fingerprint({k: saved[k] for k in ("schema", "mode", "sources", "source_stats", "working_fasta")})
        for ext, field in (("bin", "bin_stat"), ("sqlite", "db_stat")):
            target = receipt.with_name(f"{key}.qblocks.{ext}")
            receipt.with_suffix("." + ext).rename(target)
            saved[field] = dict(FamilyTools.file_stat_identity(target), dev=58)
        receipt = receipt.rename(receipt.with_name(key + ".qblocks.json"))
        receipt.write_text(json.dumps(saved))
        with mount(59), patch.object(ont, "_build_qblocks_sidecar", side_effect=AssertionError("rebuilt")):
            self.assertEqual(lookup(), expected)
            ref, = self.cache.glob("*.qblocks.ref")
            self.assertEqual(json.loads(ref.read_text()), key)
            with patch.object(ont, "_find_legacy_qblocks", side_effect=AssertionError("rescanned")):
                self.assertEqual(lookup(), expected)
                saved["db_stat"]["ino"] += 1
                receipt.write_text(json.dumps(saved))
                with self.assertRaisesRegex(ValueError, "cache changed"):
                    lookup()
                ref.write_text(json.dumps("../escape"))
                with self.assertRaisesRegex(ValueError, "cache changed"):
                    lookup()

    def test_non_device_stat_changes_and_forged_bin_stat_fail_closed(self):
        contract = ont.source_contract(self.gz)

        def lookup():
            return ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=self.wf)

        lookup()
        receipt, = self.cache.glob("*.qblocks.json")
        original = receipt.read_text()
        for field in ("size", "mtime_ns", "ctime_ns", "ino"):
            bad = dict(contract[0]["stat"], dev=58)
            bad[field] += 1
            with self.assertRaisesRegex(ValueError, "Original ONT FASTQ changed"):
                ont._verify_sources([dict(contract[0], stat=bad)])
            for key in ("db_stat", "bin_stat", "source_stats", "sources", "working_fasta"):
                with self.subTest(field=field, key=key):
                    saved = json.loads(original)
                    st = saved[key]
                    if isinstance(st, list):
                        st = st[0]
                    st = st.get("stat", st)
                    st["dev"] = 58
                    st[field] += 1
                    receipt.write_text(json.dumps(saved))
                    with self.assertRaisesRegex(ValueError, "cache changed"):
                        lookup()
        binary = receipt.with_suffix(".bin")
        data = bytearray(binary.read_bytes())
        data[-1] ^= 1
        binary.write_bytes(data)
        saved = json.loads(original)
        saved["bin_stat"] = FamilyTools.file_stat_identity(binary)
        receipt.write_text(json.dumps(saved))
        with self.assertRaisesRegex(ValueError, "cache changed"):
            lookup()

    def test_same_process_device_mismatch_is_not_portable(self):
        contract = ont.source_contract(self.gz)
        ont._qblocks_lookup(["r2"], contract, self.cache)
        real_lstat = os.lstat
        for suffix in (".sqlite", ".bin"):
            def swapped(path, *args, **kwargs):
                st = real_lstat(path, *args, **kwargs)
                if str(path).endswith(suffix):
                    return SimpleNamespace(st_mode=st.st_mode, st_dev=st.st_dev + 1, st_ino=st.st_ino)
                return st
            with self.subTest(suffix=suffix), patch.object(os, "lstat", swapped):
                with self.assertRaisesRegex(ValueError, "cache changed"):
                    ont._qblocks_lookup(["r2"], contract, self.cache)

    def test_out_of_order_workers_identical_bytes_and_hashes(self):
        packed = ont._pack_qblock
        second_done = threading.Event()

        def delayed(items):
            first = items[0][0]
            if first == b"r0":
                self.assertTrue(second_done.wait(5), "no parallel work")
            result = packed(items)
            if first == b"r2":
                second_done.set()
            return result

        contract = ont.source_contract(self.gz)

        def build(threads):
            cache = self.root / str(threads)
            ont.restore_fastq(self.selected, contract, self.out, cache, threads=threads)
            receipt, = cache.glob("*.qblocks.json")
            saved = json.loads(receipt.read_text())
            self.assertEqual(saved["blocks"], 19)
            data = []
            for ext, field in (("bin", "bin_sha256"), ("sqlite", "db_sha256")):
                blob = receipt.with_suffix("." + ext).read_bytes()
                self.assertEqual(hashlib.sha256(blob).hexdigest(), saved[field])
                data.append(blob)
            return receipt.name, data

        with patch.object(ont, "QBLOCK_RECORDS", 2), patch.object(ont, "FULL_INDEX_MAX_BYTES", 0), \
                patch.object(ont, "_SQL_INSERT_BATCH", 5):
            reference = build(1)
            with patch.object(ont, "_pack_qblock", delayed):
                self.assertEqual(build(4), reference)

    def test_backpressure_caps_submitted_blocks(self):
        class Queue(ont.deque):
            peak = 0

            def append(self, future):
                super().append(future)
                self.peak = max(self.peak, len(self))

        contract = ont.source_contract(self.gz)
        with patch.object(ont, "QBLOCK_RECORDS", 1):
            for threads, bound in ((1, 2), (4, 8), (32, 16)):
                pending = Queue()
                with patch.object(ont, "deque", return_value=pending):
                    ont._qblocks_lookup(["r2"], contract, self.cache / str(threads), threads=threads)
                self.assertEqual(pending.peak, bound)
                self.assertFalse(pending)

    def test_worker_failure_does_not_publish_partial_cache(self):
        contract = ont.source_contract(self.gz)
        with patch.object(ont, "_pack_qblock", side_effect=RuntimeError("packing failed")):
            with self.assertRaisesRegex(RuntimeError, "packing failed"):
                ont._qblocks_lookup(["r2"], contract, self.cache, threads=4)
        self.assertFalse([p for p in self.cache.iterdir() if p.suffix != ".lock"])

    def test_pigz_bounds(self):
        with patch.object(ont.shutil, "which", return_value="pigz"), patch.object(os, "cpu_count", return_value=24), \
                patch.object(ont.subprocess, "Popen") as popen:
            for threads, count in ((None, 8), (40, 8), (0, 1), ("3", 3)):
                popen.return_value.stdout = io.BytesIO()
                popen.return_value.stderr = io.BytesIO()
                popen.return_value.wait.return_value = 0
                with ont._open_fastq_binary(self.gz, threads=threads):
                    pass
                self.assertEqual(popen.call_args.args[0], ["pigz", "-dc", "-p", str(count), str(self.gz)])
