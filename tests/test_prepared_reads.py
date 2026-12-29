"""Original input provenance for normalized FASTA and the AutoGapfiller cache."""
import json
import hashlib
import runpy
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
from FamilyTools import content_hash, file_stat_identity
from ONTAssemblyReads import restore_fastq, source_contract
from TelSeeker import TelSeeker

BIN = Path(__file__).resolve().parents[1] / "bin"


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

    def test_external_cgat_byte_sha256_interop_at_and_above_1mib(self):
        """Finding #1: ExternalReads.validate matches real byte SHA-256 receipts for >=1 MiB FASTAs."""
        from ExternalReads import validate
        import hashlib
        raw = self.root / "raw_1mib.fa"
        raw_bytes = b">raw\n" + (b"ACGT" * 262144) + b"\n"  # 1,048,576 bases (> 1 MiB)
        raw.write_bytes(raw_bytes)
        raw_sha = hashlib.sha256(raw_bytes).hexdigest()
        binding = dict(
            recipe="cgat.reads-to-fasta.v2",
            inputs=[dict(path=str(raw.resolve()), sha256=raw_sha)],
            id_recipe="cgat_<binding16>_<input_index>_<record_index>",
        )
        key = hashlib.sha256(json.dumps(binding, sort_keys=True, separators=(",", ":")).encode()).hexdigest()[:16]
        fasta = self.root / f"reads_{key}.fa"
        hdr = f">cgat_{key}_1_1\n"
        fa_bytes = hdr.encode() + (b"ACGT" * 262144) + b"\n"
        fasta.write_bytes(fa_bytes)
        fai = Path(str(fasta) + ".fai")
        fai_bytes = f"cgat_{key}_1_1\t1048576\t{len(hdr)}\t1048576\t1048577\n".encode()
        fai.write_bytes(fai_bytes)
        ids = self.root / "read_ids.tsv.gz"
        ids_bytes = b"id-map"
        ids.write_bytes(ids_bytes)
        m = self.root / "conversion_1mib.json"
        m_bytes = json.dumps(dict(
            schema="cgat.refinement-reads",
            schema_version=1,
            reads=1,
            bases=1048576,
            binding=binding,
            outputs={
                fasta.name: hashlib.sha256(fa_bytes).hexdigest(),
                fai.name: hashlib.sha256(fai_bytes).hexdigest(),
                ids.name: hashlib.sha256(ids_bytes).hexdigest(),
            },
        )).encode()
        m.write_bytes(m_bytes)
        parts = self.root / "parts_1mib"
        parts.mkdir()
        chunk = parts / "001.fa"
        chunk.write_bytes(fa_bytes)
        (parts / "parts.json").write_text(json.dumps(dict(
            schema="cgat.degap-parts.v1",
            size=100000,
            conversion_sha256=hashlib.sha256(m_bytes).hexdigest(),
            # Large shards must explicitly distinguish byte SHA from legacy stat-v1.
            digest_mode="sha256",
            pool_sha256=hashlib.sha256(fa_bytes).hexdigest(),
            pool_stat=file_stat_identity(fasta),
            total_bytes=len(fa_bytes),
            outputs={chunk.name: hashlib.sha256(fa_bytes).hexdigest()},
        )))
        info = validate("hifi", [raw], fasta, parts, self.root / "out_1mib", m)
        self.assertEqual(info["path"], str(fasta))
        info_no_raw = validate("hifi", [], fasta, parts, self.root / "out_1mib_noraw", m)
        self.assertEqual(info_no_raw["path"], str(fasta))


def external(root, kind):
    root.mkdir()
    raw = root / 'original.fq'
    seq = 'ACGT' * (10 if kind == 'ont' else 2)
    quality = 'a' * len(seq)
    raw.write_text(f'@id\n{seq}\n+\n{quality}\n')
    binding = dict(recipe='cgat.reads-to-fasta.v2', inputs=[dict(path=str(raw), sha256=content_hash(raw))],
                   id_recipe='cgat_<binding16>_<input_index>_<record_index>')
    key = hashlib.sha256(json.dumps(binding, sort_keys=True, separators=(',', ':')).encode()).hexdigest()[:16]
    read_id = f'cgat_{key}_1_1'
    fa = root / f'reads_{key}.fa'
    fa.write_text(f'>{read_id}\n{seq}\n')
    fai = Path(str(fa) + '.fai')
    fai.write_text(f'{read_id}\t{len(seq)}\t{len(read_id)+2}\t{len(seq)}\t{len(seq)+1}\n')
    ids = root / 'read_ids.tsv.gz'
    ids.write_bytes(b'test-map')
    manifest = root / 'conversion.json'
    manifest.write_text(json.dumps(dict(schema='cgat.refinement-reads', schema_version=1, binding=binding,
                                        reads=1, bases=len(seq), outputs={p.name: content_hash(p) for p in (fa, fai, ids)})))
    parts = root / 'degap-parts-v1'
    parts.mkdir()
    chunk = parts / 'chunk-00000001.fa'
    shutil.copyfile(fa, chunk)
    (parts / 'parts.json').write_text(json.dumps(dict(schema='cgat.degap-parts.v1', size=100000,
        conversion_sha256=content_hash(manifest), outputs={chunk.name: content_hash(chunk)})))
    return raw, fa, parts, manifest


@unittest.skipUnless(shutil.which('seqkit'), 'requires native seqkit stats')
class NativeReadTests(unittest.TestCase):
    def check_inputs(self, kinds):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            genome, out = root / 'genome.fa', root / 'out'
            genome.write_text('>chr\n' + 'A' * 100 + '\n')
            argv = ['DEGAP.py', '--mode', 'telseeker', '-o', str(out), '--genome', str(genome),
                    '--motif', 'TTTAGGG', '-e', 'chr.R', '--remove', '3', '--read-subtraction', 'off']
            inputs = {k: external(root/k, k) for k in kinds}
            for kind, (raw, fasta, parts, manifest) in inputs.items():
                if kind == 'ont':
                    argv.extend(['--ont', str(raw)])
                for k, p in [('fasta', fasta), ('parts', parts), ('manifest', manifest)]:
                    argv.extend([f'--prepared-{kind}-{k}', str(p)])
            real = subprocess.run
            def checked(cmd, *args, **kw):
                self.assertNotIn(cmd[1], ('split', 'fq2fa'))
                return real(cmd, *args, **kw)
            with patch.object(sys, 'argv', argv), patch.object(TelSeeker, 'run', autospec=True) as run, patch('subprocess.run', checked):
                runpy.run_path(str(BIN/'DEGAP.py'))
            runner = run.call_args.args[0]
            self.assertEqual(Path(runner.readsDict).name, kinds[0] + '_reads.idx')
            self.assertTrue(Path(runner.readsDict).is_file())
            info = json.loads((out/'processed_reads/manifest.json').read_text())
            for kind, (raw, fa, parts, _) in inputs.items():
                alias = out / 'processed_reads' / f'{kind}_reads.fa'
                self.assertTrue(alias.samefile(fa))
                self.assertTrue(Path(str(alias)+'.fai').samefile(str(fa)+'.fai'))
                self.assertTrue((out/f'{kind}_reads_part').samefile(parts))
                if kind == 'ont':
                    src = source_contract(runner.original_reads_info['original_ont'])
                    src[0]['id_prefix'] = info['normalized_ids']['ont']
                    restored = root/'restored.fq'
                    restore_fastq(alias, src, restored, root/'cache')
                    self.assertEqual(restored.read_text().splitlines()[-1], raw.read_text().splitlines()[-1])
            if len(kinds) == 2:
                self.assertNotEqual(runner.ontSeedLen, runner.hifiSeedLen)

    def test_hifi(self): self.check_inputs(['hifi'])
    def test_ont_only(self): self.check_inputs(['ont'])
    def test_mixed(self): self.check_inputs(['hifi', 'ont'])
