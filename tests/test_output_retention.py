import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from ExtensionFamilies import fingerprint
from FamilyResult import SCHEMA, load_result
from FamilyTools import content_hash
from OutputRetention import clean_auto


class RetentionTests(unittest.TestCase):
    def fixture(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name) / 'out'
        job = root / '03.gap_filling/chr.1.bidirectional'
        pre = root / '01.reads_preprocessor'
        for directory in (job/'round1/hifiasm', job/'process', pre/'processed_reads',
                          pre/'hifi_reads_part', root/'04.genome_integration', root/'05.visualization'):
            directory.mkdir(parents=True)
        outside = root.parent/'source'
        outside.mkdir()
        (outside/'keep.bam').touch()
        (job/'round1/shared').symlink_to(outside)
        files = {'out.final.fa': '>x\nAA\n', 'family-components.fa': '>x\nAA\n',
                 'process.agp': 'agp', 'process.log': 'log', 'process.summary': 'summary',
                 'family-report.html': '<html/>'}
        for name, text in files.items():
            (job/name).write_text(text)
        result = dict(schema=SCHEMA, status='closed', winner={}, final_sequence='out.final.fa',
                      artifacts={k: content_hash(job/k) for k in files})
        result['payload_sha256'] = fingerprint(result)
        (job/'family-result.json').write_text(json.dumps(result))
        record = dict(chromosome='chr', gap_id='1', filled=True, final_sequence_file=str(job/'out.final.fa'))
        (job.parent/'gap_filling_results.json').write_text(json.dumps(dict(gaps=[record], summary=dict(total_gaps=1))))
        (job.parent/'job_manager_config.json').write_text(json.dumps(dict(jobs=[dict(job_name=job.name)])))
        for artifact in ('04.genome_integration/integration_config.json', 'autogapfiller_summary.json',
                         '01.reads_preprocessor/preprocessing_config.json'):
            (root/artifact).write_text('{"valid":true}')
        (root/'04.genome_integration/genome.filled.fasta').write_text('>chr\nAA\n')
        (root/'05.visualization/Global.report.html').write_text('<html/>')
        for artifact in ('round1/input.sam', 'round1/input.bam', 'round1/input.paf', 'round1/basic.fa'):
            (job/artifact).touch()
        for artifact in ('processed_reads/hifi_reads.fa', 'hifi_reads_part/chunk.fa', 'HiFi.reads.stat', 'hifi_reads.idx'):
            (pre/artifact).touch()
        return root, job, pre

    def test_three_levels(self):
        for level in (1, 2, 3):
            with self.subTest(level=level):
                root, job, pre = self.fixture()
                clean_auto(root, level)
                load_result(job)
                for name in ('hifiasm', 'input.sam', 'input.bam', 'input.paf'):
                    self.assertEqual((job/'round1'/name).exists(), level == 3)
                self.assertEqual((job/'round1/basic.fa').exists(), level != 1)
                for name in ('processed_reads/hifi_reads.fa', 'hifi_reads_part/chunk.fa', 'hifi_reads.idx'):
                    self.assertEqual((pre/name).exists(), level != 1)
                for artifact in ('01.reads_preprocessor/HiFi.reads.stat', '04.genome_integration/genome.filled.fasta',
                                 '03.gap_filling/gap_filling_results.json', '05.visualization/Global.report.html'):
                    self.assertTrue((root/artifact).is_file())
                self.assertTrue((root.parent/'source/keep.bam').is_file())

    def test_failed_publication_never_deletes(self):
        for artifact in ('04.genome_integration/genome.filled.fasta', '05.visualization/Global.report.html',
                         '03.gap_filling/gap_filling_results.json', '03.gap_filling/chr.1.bidirectional/out.final.fa',
                         'autogapfiller_summary.json', '03.gap_filling/job_manager_config.json'):
            with self.subTest(artifact=artifact):
                root, job, pre = self.fixture()
                (root/artifact).write_text('')
                with self.assertRaises(ValueError):
                    clean_auto(root, 1)
                self.assertTrue((job/'round1/input.sam').exists())
                self.assertTrue((pre/'processed_reads/hifi_reads.fa').exists())

    def test_ancestor_alias_and_linked_root(self):
        root, job, pre = self.fixture()
        alias = root.parent / "alias"
        alias.symlink_to(root.parent)
        linked = root.parent / "linked"
        linked.symlink_to(root)
        with self.assertRaisesRegex(ValueError, "Unsafe cleanup"):
            clean_auto(linked, 1)
        clean_auto(alias / root.name, 1)
        self.assertFalse((job / "round1").exists())

    def test_worker_retention(self):
        from types import SimpleNamespace
        from AutoGapfiller import AutoGapfiller
        pipeline = AutoGapfiller.__new__(AutoGapfiller)
        args = dict.fromkeys("hifi ont thread edge MaximumExtensionLength MaximumExtensionRound kmer_filter kmer_size kmer_num".split())
        for setup in (False, True):
            for level in (1, 2, 3):
                pipeline.args = SimpleNamespace(**args, setup_only=setup, remove=level)
                self.assertEqual(pipeline._build_degap_params()["remove"], level if setup else max(level, 2))

    def test_read_subtraction_retention_levels(self):
        for level in (1, 2, 3):
            with self.subTest(level=level):
                root, job, pre = self.fixture()
                outside = root.parent / 'external_sub'
                outside.mkdir(exist_ok=True)
                ext_keep = outside / 'keep.paf'
                ext_keep.write_text('external')
                for kind in ('hifi', 'ont'):
                    sub_dir = pre / 'read-subtraction' / kind
                    sub_dir.mkdir(parents=True)
                    (sub_dir / f'filtered_{kind}.fa').write_text('>r\nACGT\n')
                    (sub_dir / f'filtered_{kind}.fa.fai').write_text('r\t4\t3\t4\t5\n')
                    (sub_dir / 'whole.paf').write_text('paf\n')
                    (sub_dir / 'read-subtraction.json').write_text('{"schema":"degap.read-subtraction.v1"}\n')
                    (sub_dir / 'subtracted_ids.txt.gz').write_bytes(b'gz')
                    (sub_dir / 'ext_link').symlink_to(outside)
                clean_auto(root, level)
                for kind in ('hifi', 'ont'):
                    sub_dir = pre / 'read-subtraction' / kind
                    self.assertEqual((sub_dir / f'filtered_{kind}.fa').exists(), level != 1)
                    self.assertEqual((sub_dir / f'filtered_{kind}.fa.fai').exists(), level != 1)
                    self.assertEqual((sub_dir / 'whole.paf').exists(), level == 3)
                    self.assertTrue((sub_dir / 'read-subtraction.json').is_file())
                    self.assertTrue((sub_dir / 'subtracted_ids.txt.gz').is_file())
                self.assertEqual(ext_keep.read_text(), 'external')


class TelSeekerRetentionTests(unittest.TestCase):
    def test_verified_publication_before_cleanup_no_external_traversal(self):
        from OutputRetention import clean_job
        for level in (1, 2, 3):
            with self.subTest(level=level), tempfile.TemporaryDirectory() as tmp:
                base = Path(tmp)
                root = base/'job'
                shared = base/'scratch'
                shared.mkdir()
                keep = shared/'reads.bam'
                keep.write_bytes(b'immutable')
                job = root/'part2.chr.end.job/chr.R'
                check = job/'direct.check'
                check.mkdir(parents=True)
                for d in ('genome.telomere.check', 'visual.report', 'part3.integration.results'):
                    (root/d).mkdir()
                (root/'hifi_reads_part').symlink_to(shared)
                (job/'processed_reads').symlink_to(shared)
                (job/'telomere-alignments').symlink_to(shared)
                (root/'genome.telomere.check/need_extension_chr_end.txt').write_text('chr.R\n')
                csv_file = root/'part3.integration.results/check_part2_jobs.csv'
                csv_file.write_text('Chr_end,Extended\nchr.R,yes\n')
                for fa in (job/'linker.fa', check/'direct.linker.fa', root/'part3.integration.results/final.genome.fa'):
                    fa.write_text('>seq\nACGT\n')
                (job/'linker.info').write_text('Connection Method: direct\n')
                receipt = dict(schema='telomere-check-v1', connection={'linker_file': str(check/'direct.linker.fa')},
                               files={'direct.linker.fa': content_hash(check/'direct.linker.fa')})
                receipt['payload_sha256'] = fingerprint(receipt)
                (check/'telomere-check.json').write_text(json.dumps(receipt))
                if level < 3:
                    with self.assertRaises(ValueError):
                        clean_job(root, level, 'telseeker')
                    self.assertTrue((root/'hifi_reads_part').is_symlink())
                (root/'visual.report/Global.report.html').write_text('<html/>')
                clean_job(root, level, 'telseeker')
                self.assertEqual((job/'telomere-alignments').is_symlink(), level != 1)
                self.assertEqual((root/'hifi_reads_part').is_symlink(), level != 1)
                self.assertEqual(keep.read_bytes(), b'immutable')
                self.assertTrue((job/'linker.fa').is_file())
                self.assertTrue(csv_file.is_file())
