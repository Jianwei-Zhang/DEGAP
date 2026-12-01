"""Original input provenance for normalized FASTA and the AutoGapfiller cache."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from AutoGapfillerPart1 import ReadsPreprocessor
from PreparedReads import contract, prepare


@unittest.skipUnless(shutil.which("seqkit"), "seqkit required for prepared-read tests")
class PreparedReadsTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.a = self.root / "a.fa"
        self.b = self.root / "b.fa"
        self.a.write_text(">readA\nACGTACGTACGT\n")
        self.b.write_text(">readB\nTGCATGCATGCA\n")
        self.prepared = self.root / "processed_reads"

    def test_ordered_sources_and_symlinked_cache(self):
        expected = contract([self.a, self.b], None)
        fasta = prepare(self.prepared, expected)["hifi"]
        self.assertLess(fasta.read_text().index(">readA"), fasta.read_text().index(">readB"))
        link = self.root / "shared"
        link.symlink_to(self.prepared, target_is_directory=True)
        stamp = fasta.stat().st_mtime_ns
        with patch("PreparedReads.subprocess.run", side_effect=AssertionError("must not convert again")):
            prepare(link, expected)
            with self.assertRaisesRegex(ValueError, "Original read inputs"):
                prepare(link, contract([self.b, self.a], None))
            with self.assertRaisesRegex(ValueError, "Original read inputs"):
                prepare(link, contract(self.a, self.b))
        self.assertEqual(fasta.stat().st_mtime_ns, stamp)
        fasta.write_text(">other\nCCCCCCCCCCCC\n")
        with self.assertRaisesRegex(ValueError, "Prepared reads changed"):
            prepare(link, expected)

    def test_interrupted_preparation_can_recover_only_with_same_sources(self):
        expected = contract(self.a, self.b)
        with patch("PreparedReads.subprocess.run", side_effect=subprocess.CalledProcessError(1, "seqkit")):
            with self.assertRaises(subprocess.CalledProcessError):
                prepare(self.prepared, expected)
        self.assertIsNone(json.loads((self.prepared / "manifest.json").read_text())["artifacts"])
        self.assertFalse((self.prepared / "hifi_reads.fa").exists())
        with self.assertRaisesRegex(ValueError, "Original read inputs"):
            prepare(self.prepared, contract(self.b, self.a))
        self.assertEqual(set(prepare(self.prepared, expected)), {"hifi", "ont"})

    def test_unbound_legacy_fasta_not_adopted(self):
        self.prepared.mkdir()
        fasta = self.prepared / "hifi_reads.fa"
        fasta.write_text(">older\nACGT\n")
        with self.assertRaisesRegex(ValueError, "lack an input manifest"):
            prepare(self.prepared, contract(self.a, None))
        self.assertFalse((self.prepared / "manifest.json").exists())
        self.assertEqual(fasta.read_text(), ">older\nACGT\n")

    def test_auto_cache_checks_inputs_before_reusing_config(self):
        pre = ReadsPreprocessor(self.root / "auto")
        with (patch.object(pre, "_build_index"), patch.object(pre, "_split_reads"),
              patch.object(pre, "_generate_stats", return_value={})):
            pre.process(self.a)
        config = pre.output_dir / "preprocessing_config.json"
        original_config = config.read_bytes()
        self.assertTrue(ReadsPreprocessor(self.root / "auto").process(self.a)["skipped"])
        self.a.write_text(">different\nCCCCCCCCCCCC\n")
        with self.assertRaisesRegex(ValueError, "preprocessing inputs or depth options changed"):
            ReadsPreprocessor(self.root / "auto").process(self.a)
        self.assertEqual(config.read_bytes(), original_config)

    def test_shared_fasta_and_parts_bypass_both_seqkit_steps(self):
        pre = ReadsPreprocessor(self.root / 'auto')
        parts = self.root / 'chunks'
        parts.mkdir()
        (parts/'001.fa').write_bytes(self.a.read_bytes())
        with (patch.object(pre, '_build_index'), patch.object(pre, '_generate_stats', return_value={}),
              patch('subprocess.run', side_effect=AssertionError('unexpected conversion or split'))):
            pre.process(prepared_ont_fasta=self.a, prepared_ont_parts=parts)
        self.assertTrue((pre.processed_dir/'ont_reads.fa').samefile(self.a))
        self.assertTrue((pre.output_dir/'ont_reads_part').samefile(parts))
        (parts/'001.fa').write_bytes(self.b.read_bytes())
        with self.assertRaisesRegex(ValueError, 'mismatched'):
            pre.process(prepared_ont_fasta=self.a, prepared_ont_parts=parts)

    def test_shared_fasta_only_writes_split_and_index_locally(self):
        pre = ReadsPreprocessor(self.root / 'auto')
        before = set(self.root.iterdir())
        run = subprocess.run
        def no_conversion(command, **kwargs):
            self.assertNotIn('fq2fa', command)
            return run(command, **kwargs)
        with patch('subprocess.run', side_effect=no_conversion):
            pre.process(prepared_hifi_fasta=self.a)
        self.assertEqual(set(self.root.iterdir()), before)
        self.assertTrue(list((pre.output_dir/'hifi_reads_part').glob('*.fasta')))
        self.assertTrue((pre.processed_dir/'hifi_reads.fa.fai').is_file())

    def test_normalized_manifest_binds_raw_fasta_index_parts_and_quality(self):
        from ExternalReads import validate
        from FamilyTools import content_hash
        from ONTAssemblyReads import restore_fastq
        from PreparedReads import sources
        import hashlib
        raw = self.root / "original.fq"
        raw.write_text("@r desc\nacgt\n+\nabcd\n")
        binding = dict(recipe="cgat.reads-to-fasta.v2", inputs=sources(raw), id_recipe="cgat_<binding16>_<input_index>_<record_index>")
        key = hashlib.sha256(json.dumps(binding, sort_keys=True, separators=(",", ":")).encode()).hexdigest()[:16]
        fasta = self.root / f"reads_{key}.fa"
        fasta.write_text(f">cgat_{key}_1_1\nACGT\n")
        fai = Path(str(fasta) + ".fai")
        fai.write_text(f"cgat_{key}_1_1\t4\t29\t4\t5\n")
        ids = self.root / "read_ids.tsv.gz"
        ids.write_bytes(b"id-map")
        m = self.root / "conversion.json"
        m.write_text(json.dumps(dict(schema="cgat.refinement-reads", schema_version=1, reads=1, bases=4, binding=binding, outputs={p.name:content_hash(p) for p in (fasta, fai, ids)})))
        parts = self.root / "parts"
        parts.mkdir()
        chunk = parts / "001.fa"
        chunk.write_bytes(fasta.read_bytes())
        (parts / "parts.json").write_text(json.dumps(dict(schema="cgat.degap-parts.v1", size=100000, conversion_sha256=content_hash(m), outputs={chunk.name:content_hash(chunk)})))
        with patch("ExternalReads._digest", side_effect=AssertionError("record scan")):
            info = validate("ont", [raw], fasta, parts, self.root/"out", m)
        out = self.root / "selected.fq"
        restore_fastq(fasta, [dict(sources(raw)[0], id_prefix=info["id_prefix"])], out, self.root/"cache")
        self.assertIn("\nACGT\n+\nabcd\n", out.read_text())
        for p in (raw, chunk, fasta, fai):
            original = p.read_bytes()
            p.write_bytes(original + b"X")
            with self.assertRaises(ValueError):
                validate("ont", [raw], fasta, parts, self.root/"out", m)
            p.write_bytes(original)
