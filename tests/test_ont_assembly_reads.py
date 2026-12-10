import gzip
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
