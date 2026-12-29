import gzip
import hashlib
import os
import json
from pathlib import Path
import sqlite3
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from Bio import SeqIO
from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import ONTAssemblyReads as ont
from ONTAssemblyReads import restore_fastq, source_contract, prepare_ont_fastq
from GapFillerClass import mummer  # Existing tool modules initialize through this entrypoint.
from FindExtensionContigs import FindExtensionContigs


class ONTQualityTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.original = self.root / "reads.fastq"
        self.sequence = "AACCGTATGGCAT"
        self.quality = "!#$%&()*+,-./"
        self.original.write_text("@r1 original header\n" + self.sequence + "\n+\n" + self.quality + "\n")
        self.selected = self.root / "selected.fa"
        self.output = self.root / "out.fastq"
        self.cache = self.root / "cache"

    def restore(self, sequence=None, read_id="r1", sources=None):
        self.selected.write_text(">" + read_id + "\n" + (sequence or self.sequence) + "\n")
        restore_fastq(self.selected, source_contract(sources or self.original), self.output, self.cache)
        return SeqIO.read(self.output, "fastq")

    def scores(self, chars):
        return [ord(c)-33 for c in chars]

    def test_forward_and_reverse_preserve_true_qualities_and_cache(self):
        record = self.restore()
        self.assertEqual(record.letter_annotations["phred_quality"], self.scores(self.quality))
        database, = self.cache.glob("*.sqlite")
        stamp = database.stat().st_mtime_ns
        with patch("ONTAssemblyReads.FastqGeneralIterator", side_effect=AssertionError("reparsed original reads")):
            record = self.restore(str(Seq(self.sequence).reverse_complement()))
        self.assertEqual(record.letter_annotations["phred_quality"], self.scores(self.quality[::-1]))
        self.assertEqual(database.stat().st_mtime_ns, stamp)

    def test_unambiguous_forward_and_reverse_trims(self):
        record = self.restore(self.sequence[2:10])
        self.assertEqual(record.letter_annotations["phred_quality"], self.scores(self.quality[2:10]))
        record = self.restore(str(Seq(self.sequence[2:10]).reverse_complement()))
        self.assertEqual(record.letter_annotations["phred_quality"], self.scores(self.quality[2:10][::-1]))

    def test_gzip_multiple_sources_and_selected_order(self):
        second = self.root / "second.fq.gz"
        with gzip.open(second, "wt") as stream:
            stream.write("@r2\nGTCAAAA\n+\n1234567\n")
        self.selected.write_text(">r2\nGTCAAAA\n>r1\n"+self.sequence+"\n")
        restore_fastq(self.selected, source_contract([self.original, second]), self.output, self.cache)
        records=list(SeqIO.parse(self.output,"fastq"))
        self.assertEqual([r.id for r in records],["r2","r1"])
        self.assertEqual(records[0].letter_annotations["phred_quality"],self.scores("1234567"))

    def test_missing_id_fails_without_partial_fastq(self):
        with self.assertRaisesRegex(ValueError,"missing"):
            self.restore(read_id="absent")
        self.assertFalse(self.output.exists())

    def test_mismatched_sequence_fails(self):
        with self.assertRaisesRegex(ValueError,"mismatches"):
            self.restore("TTTTGGGGAAAA")
        self.assertFalse(self.output.exists())

    def test_ambiguous_trimming_fails(self):
        with self.assertRaisesRegex(ValueError,"ambiguous|Ambiguous"):
            self.restore("A")

    def test_duplicate_original_ids_fail(self):
        with self.assertRaisesRegex(ValueError,"Duplicate ONT"):
            self.restore(sources=[self.original,self.original])
        self.assertFalse(list(self.cache.glob("*.json")))

    def test_duplicate_selected_ids_fail(self):
        self.selected.write_text((">r1\n"+self.sequence+"\n")*2)
        with self.assertRaisesRegex(ValueError,"Duplicate"):
            restore_fastq(self.selected,source_contract(self.original),self.output,self.cache)
        self.assertFalse(self.output.exists())

    def test_fasta_source_is_rejected_without_fake_qualities(self):
        self.original.write_text(">r1\n"+self.sequence+"\n")
        with self.assertRaisesRegex(ValueError,"FASTQ.*not FASTA"):
            self.restore()
        self.assertFalse(list(self.cache.glob("*.json")))

    def test_absent_original_source_is_actionable(self):
        base=SimpleNamespace(out=str(self.root),original_reads_info=None)
        with self.assertRaisesRegex(ValueError,"genuine qualities"):
            prepare_ont_fastq(self.selected,base,self.output)

    def test_quality_only_input_change_rejects_pinned_contract(self):
        contract=source_contract(self.original)
        self.original.write_text(self.original.read_text().replace(self.quality,"I"*len(self.sequence)))
        with self.assertRaisesRegex(ValueError,"FASTQ changed"):
            restore_fastq(self.selected,contract,self.output,self.cache)

    def test_quality_only_change_changes_contract(self):
        before=source_contract(self.original)
        self.original.write_text(self.original.read_text().replace(self.quality,"I"*len(self.sequence)))
        self.assertNotEqual(before,source_contract(self.original))

    def test_corrupt_cache_is_not_silently_rebuilt(self):
        self.restore()
        database, = self.cache.glob("*.sqlite")
        database.write_bytes(b"broken")
        with self.assertRaisesRegex(ValueError,"cache changed"):
            self.restore()

    def test_malformed_quality_is_not_indexed(self):
        self.original.write_text("@r1\nACGT\n+\n!!!\n")
        with self.assertRaisesRegex(ValueError,"valid original FASTQ"):
            self.restore()
        self.assertFalse(list(self.cache.glob("*.json")))

    def test_ont_only_and_mixed_fallback_choose_ont_preparation(self):
        for data_type,status in (("ont",None),("mixed","ont_only")):
            with self.subTest(data_type=data_type):
                obj=FindExtensionContigs.__new__(FindExtensionContigs)
                obj.data_type=data_type
                obj.extensionReads=SimpleNamespace(mixed_mode_status=status)
                obj._prepareONTOnlyReads=lambda:"original-quality.fastq"
                obj._prepareHiFiOnlyReads=lambda:self.fail("ONT was treated as HiFi")
                self.assertEqual(obj._assembly_mode(),"ont")
                self.assertEqual(obj.prepareHifiasmReads(),"original-quality.fastq")

    def test_hifi_only_mixed_fallback_does_not_require_ont_qualities(self):
        obj=FindExtensionContigs.__new__(FindExtensionContigs)
        obj.data_type="mixed"
        obj.extensionReads=SimpleNamespace(mixed_mode_status="hifi_only")
        obj._prepareHiFiOnlyReads=lambda:"hifi.fa"
        self.assertEqual(obj._assembly_mode(),"hifi")
        self.assertEqual(obj.prepareHifiasmReads(),"hifi.fa")

    def _compressed_reads(self):
        gz = self.root / "original.fq.gz"
        gz.write_bytes(gzip.compress(b"@r1\nACGT\n+\nIIII\n@r2\nGGGG\n+\n1234\n@r3\nAAAA\n+\nJJJJ\n"))
        return source_contract(gz)

    def _working(self, folder, ids):
        path = self.root / folder / "filtered_ont.fa"
        path.parent.mkdir()
        bases = {"r1": "ACGT", "r2": "GGGG", "r3": "AAAA"}
        path.write_text("".join(f">{name}\n{bases[name]}\n" for name in ids))
        return path

    def test_qblocks_full_adopts_subset_without_scanning_ids_or_copying(self):
        contract = self._compressed_reads()
        expected = ont._qblocks_lookup(["r2"], contract, self.cache)
        working = self._working("new", ["r2"])
        with patch.object(ont, "_iter_working_fasta_ids", side_effect=AssertionError("scanned")), \
             patch.object(ont, "_open_fastq_binary", side_effect=AssertionError("reopened")):
            self.assertEqual(ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=working), expected)
        self.assertEqual(len(list(self.cache.glob("*.qblocks.ref"))), 1)
        self.assertEqual(len(list(self.cache.glob("*.qblocks.bin"))), 1)

    def test_qblocks_cross_subset_paired_fai_and_warm_ref(self):
        contract = self._compressed_reads()
        old = self._working("old", ["r1", "r2", "r3"])
        expected = ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=old)
        old.unlink()
        working = self._working("new", ["r3", "r2"])
        fai = Path(str(working) + ".fai")
        fai.write_text("r3\t4\t4\t4\t5\nr2\t4\t13\t4\t5\n")

        def artifact(path):
            return dict(path=str(path), size=path.stat().st_size, sha256=hashlib.sha256(path.read_bytes()).hexdigest())

        (working.parent / "read-subtraction.json").write_text(json.dumps(dict(
            schema="degap.read-subtraction.v1", mode="auto", platform="ont", counts={"output_reads": 2},
            output_fai=artifact(fai), output_fasta=artifact(working),
        )))
        before = {p: p.stat() for p in self.cache.glob("*.qblocks.*") if p.suffix in (".bin", ".sqlite")}
        with patch.object(ont, "_open_fastq_binary", side_effect=AssertionError("reopened")), \
             patch.object(ont, "_iter_working_fasta_ids", side_effect=AssertionError("scanned bases")), \
             patch.object(ont, "_SQL_IN_BATCH", 1):
            self.assertEqual(ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=working), expected)
            ref, = self.cache.glob("*.qblocks.ref")
            self.assertEqual(ref.stat().st_mode & 0o777, 0o600)
            with patch.object(ont, "_ids_covered", side_effect=AssertionError("rescanned")), \
                 patch.object(ont, "_find_legacy_qblocks", side_effect=AssertionError("relisted")):
                self.assertEqual(ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=working), expected)
            for path, st in before.items():
                self.assertEqual((path.stat().st_ino, path.stat().st_ctime_ns), (st.st_ino, st.st_ctime_ns))
            self.assertEqual(len(list(self.cache.glob("*.qblocks.sqlite"))), 1)
            # A legacy bare-string ref must never authorize a different working FASTA.
            ref.write_text(json.dumps(json.loads(ref.read_text())["target"]))
            with self.assertRaisesRegex(ValueError, "cache changed"):
                ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=working)

    def test_qblocks_missing_interior_id_declines_even_when_selected_ids_match(self):
        contract = self._compressed_reads()
        old = self._working("old", ["r1", "r3"])
        ont._qblocks_lookup(["r1"], contract, self.cache, working_fasta=old)
        working = self._working("new", ["r1", "r2", "r3"])
        Path(str(working) + ".fai").write_text("r1\t4\t4\t4\t5\nr3\t4\t22\t4\t5\n")
        with patch.object(ont, "_stream_missing_reads", side_effect=AssertionError("fallback")):
            ont._qblocks_lookup(["r1"], contract, self.cache, working_fasta=working)
            self.assertEqual(ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=working)["r2"][1], "1234")
        self.assertEqual(len(list(self.cache.glob("*.qblocks.json"))), 2)
        self.assertFalse(list(self.cache.glob("*.qblocks.ref")))
        # No subset is a full request; a changed prefix is a different ID namespace.
        ont._qblocks_lookup(["r2"], contract, self.cache)
        renamed = [dict(contract[0], id_prefix="new")]
        working.write_text(">new_1_1\nACGT\n")
        ont._qblocks_lookup(["new_1_1"], renamed, self.cache, working_fasta=working)
        self.assertEqual(len(list(self.cache.glob("*.qblocks.json"))), 4)

    def test_qblocks_stale_paired_fai_does_not_hide_missing_id(self):
        contract = self._compressed_reads()
        old = self._working("old", ["r1", "r3"])
        working = self._working("new", ["r1", "r2"])
        ont._qblocks_lookup(["r1"], contract, self.cache, working_fasta=old)
        # A copied receipt/index pair with the right size, count, and offsets,
        # but the wrong FASTA hash. Relying on this pair would silently omit r2.
        fai = Path(str(working) + ".fai")
        fai.write_text("r1\t4\t4\t4\t5\nr3\t4\t13\t4\t5\n")
        (working.parent / "read-subtraction.json").write_text(json.dumps(dict(
            schema="degap.read-subtraction.v1", mode="auto", platform="ont", counts={"output_reads": 2},
            output_fai=dict(path=str(fai), size=fai.stat().st_size, sha256=hashlib.sha256(fai.read_bytes()).hexdigest()),
            output_fasta=dict(path=str(working), size=working.stat().st_size,
                              sha256=hashlib.sha256(old.read_bytes()).hexdigest()),
        )))
        ont._qblocks_lookup(["r1"], contract, self.cache, working_fasta=working)
        self.assertEqual(len(list(self.cache.glob("*.qblocks.json"))), 2)
        self.assertFalse(list(self.cache.glob("*.qblocks.ref")))

    def test_qblocks_header_coverage_and_ref_receipt_binding(self):
        contract = self._compressed_reads()
        old = self._working("old", ["r1", "r2"])
        working = self._working("new", ["r2", "r1"])
        ont._qblocks_lookup(["r1"], contract, self.cache, working_fasta=old)
        with patch.object(ont, "_build_qblocks_sidecar", side_effect=AssertionError("rebuilt")):
            self.assertEqual(ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=working)["r2"][1], "1234")
            receipt, = self.cache.glob("*.qblocks.json")
            saved = json.loads(receipt.read_text())
            saved["db_sha256"] = "0" * 64
            receipt.write_text(json.dumps(saved))
            with self.assertRaisesRegex(ValueError, "cache changed"):
                ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=working)

    def test_qblocks_strict_corruption_precedes_coverage_and_ref_publication(self):
        with patch.dict(os.environ, CGAT_STRICT_VERIFY="1"):
            contract = self._compressed_reads()
            old = self._working("old", ["r1", "r2"])
            working = self._working("new", ["r2"])
            ont._qblocks_lookup(["r1"], contract, self.cache, working_fasta=old)
            receipt, = self.cache.glob("*.qblocks.json")
            saved = json.loads(receipt.read_text())
            for field in ("db_sha256", "bin_sha256"):
                receipt.write_text(json.dumps(dict(saved, **{field: "0" * 64})))
                with patch.object(ont, "_ids_covered", side_effect=AssertionError("checked before verifying")), \
                     self.assertRaisesRegex(ValueError, "cache changed"):
                    ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=working)
                self.assertFalse(list(self.cache.glob("*.qblocks.ref")))

    def test_qblocks_paired_fai_preserves_archived_mtime_and_rejects_backdated_edit(self):
        contract = self._compressed_reads()
        old = self._working("old", ["r1", "r2", "r3"])
        expected = ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=old)
        working = self._working("archived", ["r3", "r2"])
        fai = Path(str(working) + ".fai")
        fai.write_text("r3\t4\t4\t4\t5\nr2\t4\t13\t4\t5\n")
        receipt = working.parent / "read-subtraction.json"
        receipt.write_text(json.dumps(dict(
            schema="degap.read-subtraction.v1", mode="auto", platform="ont", counts={"output_reads": 2},
            output_fai=dict(path=str(fai), size=fai.stat().st_size, sha256=hashlib.sha256(fai.read_bytes()).hexdigest()),
            output_fasta=dict(path=str(working), size=working.stat().st_size,
                              sha256=hashlib.sha256(working.read_bytes()).hexdigest()),
        )))
        # Simulate cp -a / rsync -a: mtimes are preserved in the past while ctimes are now,
        # with working written before receipt (mtime_ns <= receipt.mtime_ns and ctime_ns <= receipt.ctime_ns).
        past = 1_700_000_000_000_000_000
        os.utime(working, ns=(past, past))
        os.utime(receipt, ns=(past + 1_000_000, past + 1_000_000))
        with patch.object(ont, "_STAT_FINGERPRINT_MIN_BYTES", 1), \
             patch.object(ont, "_open_fastq_binary", side_effect=AssertionError("reopened")), \
             patch.object(ont, "_iter_working_fasta_ids", side_effect=AssertionError("scanned FASTA")):
            self.assertEqual(ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=working), expected)
        # Backdated replacement after receipt creation bumps working.ctime_ns > receipt.ctime_ns,
        # so the fast path must decline and fall back to scanning FASTA headers.
        working2 = self._working("tampered", ["r1", "r2"])
        fai2 = Path(str(working2) + ".fai")
        fai2.write_text("r3\t4\t4\t4\t5\nr2\t4\t13\t4\t5\n")
        receipt2 = working2.parent / "read-subtraction.json"
        receipt2.write_text(json.dumps(dict(
            schema="degap.read-subtraction.v1", mode="auto", platform="ont", counts={"output_reads": 2},
            output_fai=dict(path=str(fai2), size=fai2.stat().st_size, sha256=hashlib.sha256(fai2.read_bytes()).hexdigest()),
            output_fasta=dict(path=str(working2), size=working2.stat().st_size,
                              sha256=hashlib.sha256(working2.read_bytes()).hexdigest()),
        )))
        os.utime(receipt2, ns=(past + 1_000_000, past + 1_000_000))
        # Ensure coarse Linux filesystem clock ticks advance before backdating working2.
        import time
        while working2.stat().st_ctime_ns <= receipt2.stat().st_ctime_ns:
            time.sleep(0.01)
            os.utime(working2, ns=(past, past))
        scanned = []
        real_iter = ont._iter_working_fasta_ids
        with patch.object(ont, "_STAT_FINGERPRINT_MIN_BYTES", 1), \
             patch.object(ont, "_iter_working_fasta_ids", side_effect=lambda p: (scanned.append(p) or real_iter(p))):
            self.assertEqual(ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=working2), expected)
        self.assertTrue(scanned)

    def test_qblocks_cardinality_shortcut_and_early_miss_fai_verify(self):
        contract = self._compressed_reads()
        small1 = self._working("small1", ["r1"])
        small2 = self._working("small2", ["r2"])
        ont._qblocks_lookup(["r1"], contract, self.cache, working_fasta=small1)
        ont._qblocks_lookup(["r2"], contract, self.cache, working_fasta=small2)
        bigger = self._working("bigger", ["r1", "r2", "r3"])
        fai = Path(str(bigger) + ".fai")
        # Deliberately omit trailing newline to verify exact chunked line counting.
        fai.write_bytes(b"r1\t4\t4\t4\t5\nr2\t4\t13\t4\t5\nr3\t4\t22\t4\t5")
        (bigger.parent / "read-subtraction.json").write_text(json.dumps(dict(
            schema="degap.read-subtraction.v1", mode="auto", platform="ont", counts={"output_reads": 3},
            output_fai=dict(path=str(fai), size=fai.stat().st_size, sha256=hashlib.sha256(fai.read_bytes()).hexdigest()),
            output_fasta=dict(path=str(bigger), size=bigger.stat().st_size,
                              sha256=hashlib.sha256(bigger.read_bytes()).hexdigest()),
        )))
        # Neither 1-read candidate can cover 3 distinct reads: cardinality check rejects
        # both without running SQLite _ids_covered queries; _iter_working_fasta_ids runs
        # ONLY once for building the new sidecar (never for coverage fallback).
        scans = []
        real_iter = ont._iter_working_fasta_ids
        with patch.object(ont, "_ids_covered", side_effect=AssertionError("queried smaller sidecar")), \
             patch.object(ont, "_iter_working_fasta_ids", side_effect=lambda p: (scans.append(p) or real_iter(p))):
            resolved = ont._qblocks_lookup(["r3"], contract, self.cache, working_fasta=bigger)
        self.assertEqual(resolved["r3"][1], "JJJJ")
        self.assertEqual(len(scans), 1)
        self.assertEqual(len(list(self.cache.glob("*.qblocks.json"))), 3)
        # Early-miss path with equal cardinality (2 vs 2) and non-UTF8 guard in _ids_covered.
        pair_a = self._working("pair_a", ["r1", "r2"])
        pair_b = self._working("pair_b", ["r2", "r3"])
        cache2 = self.root / "cache2"
        ont._qblocks_lookup(["r1"], contract, cache2, working_fasta=pair_a)
        fai_b = Path(str(pair_b) + ".fai")
        fai_b.write_bytes(b"r3\t4\t4\t4\t5\nr2\t4\t13\t4\t5")
        (pair_b.parent / "read-subtraction.json").write_text(json.dumps(dict(
            schema="degap.read-subtraction.v1", mode="auto", platform="ont", counts={"output_reads": 2},
            output_fai=dict(path=str(fai_b), size=fai_b.stat().st_size, sha256=hashlib.sha256(fai_b.read_bytes()).hexdigest()),
            output_fasta=dict(path=str(pair_b), size=pair_b.stat().st_size,
                              sha256=hashlib.sha256(pair_b.read_bytes()).hexdigest()),
        )))
        scans2 = []
        with patch.object(ont, "_SQL_IN_BATCH", 1), \
             patch.object(ont, "_iter_working_fasta_ids", side_effect=lambda p: (scans2.append(p) or real_iter(p))):
            self.assertEqual(ont._qblocks_lookup(["r3"], contract, cache2, working_fasta=pair_b)["r3"][1], "JJJJ")
        self.assertEqual(len(scans2), 1)
        db_file, = list(cache2.glob("*.qblocks.sqlite"))[:1]
        conn = sqlite3.connect(db_file)
        try:
            self.assertFalse(ont._ids_covered(conn, [b"\xffbad"]))
        finally:
            conn.close()

    def test_streaming_mode_caches_only_selected_reads_and_validates(self):
        import ONTAssemblyReads as ont_mod
        gz = self.root / "large.fq.gz"
        with gzip.open(gz, "wt") as stream:
            stream.write("@raw1\n" + self.sequence + "\n+\n" + self.quality + "\n")
            stream.write("@raw2\nGTCAAAAGTCAAA\n+\n1234567890123\n")
            stream.write("@raw3\nTTTTTTTTTTTTT\n+\nIIIIIIIIIIIII\n")
        contract = [dict(source_contract(gz)[0], id_prefix="cgat_test")]
        self.selected.write_text(">cgat_test_1_2\nGTCAAAAGTCAAA\n")
        # Direct unit check of legacy _streaming_quality_lookup helper.
        stream_cache = self.root / "stream_cache"
        resolved = ont_mod._streaming_quality_lookup(["cgat_test_1_2"], contract, stream_cache)
        self.assertEqual(resolved, {"cgat_test_1_2": ("GTCAAAAGTCAAA", "1234567890123")})
        stream_db, = stream_cache.glob("*.sqlite")
        conn = sqlite3.connect(stream_db)
        try:
            stored = [row[0] for row in conn.execute("SELECT id FROM reads").fetchall()]
        finally:
            conn.close()
        self.assertEqual(stored, ["cgat_test_1_2"])
        with patch.object(ont_mod, "_stream_missing_reads", side_effect=AssertionError("re-streamed cached read")):
            self.assertEqual(
                ont_mod._streaming_quality_lookup(["cgat_test_1_2"], contract, stream_cache),
                {"cgat_test_1_2": ("GTCAAAAGTCAAA", "1234567890123")},
            )
        stream_db.write_bytes(b"corrupt")
        with self.assertRaisesRegex(ValueError, "cache changed"):
            ont_mod._streaming_quality_lookup(["cgat_test_1_2"], contract, stream_cache)

        # Large (> FULL_INDEX_MAX_BYTES) restore_fastq uses O(1) qblocks sidecar for .fq.gz.
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            restore_fastq(self.selected, contract, self.output, self.cache)
            rec = SeqIO.read(self.output, "fastq")
            self.assertEqual(rec.id, "cgat_test_1_2")
            self.assertEqual(rec.letter_annotations["phred_quality"], self.scores("1234567890123"))
            database, = self.cache.glob("*.qblocks.sqlite")
            # Second lookup (reverse complement) hits qblocks sidecar without re-opening raw FASTQ.
            self.selected.write_text(">cgat_test_1_2\n" + str(Seq("GTCAAAAGTCAAA").reverse_complement()) + "\n")
            with patch.object(ont_mod, "_open_fastq_binary", side_effect=AssertionError("re-streamed cached read")):
                restore_fastq(self.selected, contract, self.output, self.cache)
            rec_rc = SeqIO.read(self.output, "fastq")
            self.assertEqual(rec_rc.letter_annotations["phred_quality"], self.scores("1234567890123"[::-1]))
            # Tampered qblocks sidecar DB must be rejected.
            database.write_bytes(b"corrupt")
            with self.assertRaisesRegex(ValueError, "cache changed"):
                restore_fastq(self.selected, contract, self.output, self.cache)
            # FASTA input must be rejected immediately in indexed mode.
            fasta_bad = self.root / "bad.fa.gz"
            with gzip.open(fasta_bad, "wt") as stream:
                stream.write(">raw1\n" + self.sequence + "\n")
            bad_contract = [dict(source_contract(fasta_bad)[0], id_prefix="cgat_bad")]
            self.selected.write_text(">cgat_bad_1_1\n" + self.sequence + "\n")
            with self.assertRaisesRegex(ValueError, "FASTQ.*not FASTA"):
                restore_fastq(self.selected, bad_contract, self.output, self.root / "cache2")

    def test_mixed_ont_only_single_read_readCommon_uses_combined_file(self):
        import FindExtensionContigs as fec_mod
        round_dir = self.root / "round"
        round_dir.mkdir()
        seed = round_dir / "seed.fa"
        seed.write_text(">seed\n" + self.sequence + "\n")
        ont_only_fa = round_dir / "ont.extensionReads.left.fa"
        ont_only_fa.write_text(">ont_1\n" + self.sequence + "\n")
        missing_hifi_fa = round_dir / "hifi.extensionReads.left.fa"
        obj = FindExtensionContigs.__new__(FindExtensionContigs)
        obj.data_type = "mixed"
        obj.strict_tools = True
        obj.extensionReads = SimpleNamespace(
            mixed_mode_status="ont_only",
            extensionReads=str(missing_hifi_fa),
            extensionReadsNum=0,
            ont_extensionReads=str(ont_only_fa),
            ont_extensionReadsNum=1,
            roundInput=SimpleNamespace(
                inputSeq=str(seed),
                elongation=SimpleNamespace(roundDir=str(round_dir)),
            ),
        )
        obj.combineExtensionReadsForReadsCommon = lambda: str(ont_only_fa)
        prefilter = round_dir / "temp3_prefilter.coords"
        prefilter.write_text("1\t13\t1\t13\t13\t13\t100.0\t13\t13\t100.0\t100.0\tseed\tont_1\n")
        with patch.object(fec_mod.GapFillerClass, "mummer", return_value=str(prefilter)):
            obj.readCommon()
        self.assertEqual(obj.extensionSeqNote, "onlyOneRead")
        recs = list(SeqIO.parse(obj.readCommonResult, "fasta"))
        self.assertEqual([r.id for r in recs], ["ont_1"])

if __name__=="__main__":
    unittest.main()
