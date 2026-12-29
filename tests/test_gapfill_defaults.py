"""The CLI, whole-genome wrapper, and generated single-gap jobs agree."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from GapFillDefaults import add_options, format_options, resolve_defaults


class GapFillDefaultsTests(unittest.TestCase):
    def parse(self, argv, *, mode=True, auto=False):
        parser = argparse.ArgumentParser()
        add_options(parser, parser, gapfill=True if auto else None)
        args = parser.parse_args(argv)
        if not auto:
            resolve_defaults(args, gapfill=mode)
        return vars(args)

    def test_same_default_for_single_gap_and_genome(self):
        expected = {'MaximumExtensionRound': 20, 'MaximumExtensionLength': 500000, 'kmer_filter': True}
        self.assertEqual(self.parse([]), expected)
        self.assertEqual(self.parse([], auto=True), expected)
        self.assertEqual(self.parse([], mode=False), {'MaximumExtensionRound': None, 'MaximumExtensionLength': None, 'kmer_filter': True})
        self.assertEqual(self.parse(['--no-kmer-filter'], mode=False), {'MaximumExtensionRound': None, 'MaximumExtensionLength': None, 'kmer_filter': False})

    def test_public_help_reports_gap_defaults(self):
        for script, expected in [('DEGAP.py', 'GapFiller defaults: 20 attempts and 500000 bp'),
                                 ('AutoGapfiller.py', 'GapFiller default: 20)')]:
            with self.subTest(script=script):
                path = Path(__file__).resolve().parents[1] / 'bin' / script
                help_text = subprocess.check_output([sys.executable, str(path), '--help'], text=True)
                self.assertIn(expected, ' '.join(help_text.split()))

    def test_explicit_ten_is_not_upgraded(self):
        for auto in (False, True):
            self.assertEqual(self.parse(['--MaximumExtensionRound', '10'], auto=auto)['MaximumExtensionRound'], 10)

    def test_generated_values_preserve_zero_unlimited_and_disabled(self):
        options = ['--MaximumExtensionRound', '0', '--MaximumExtensionLength', 'unlimited', '--no-kmer-filter']
        chosen = self.parse(options, auto=True)
        tokens = [arg for option in format_options(chosen) for arg in option]
        self.assertEqual(tokens, options)
        self.assertEqual(self.parse(tokens), chosen)
        self.assertEqual(chosen, {'MaximumExtensionRound': 0, 'MaximumExtensionLength': None, 'kmer_filter': False})

    def test_generated_job_passes_explicit_overrides_to_single_gap_cli(self):
        from AutoGapfillerPart3 import JobManager
        chosen = self.parse(['--MaximumExtensionRound', 'unlimited', '--MaximumExtensionLength', '100', '--no-kmer-filter'], auto=True)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            job = root / 'gap1'
            job.mkdir()
            (root / "01.reads_preprocessor").mkdir()
            detection = root / "02.gap_detection"
            detection.mkdir()
            (detection / "gap_detection_config.json").write_text(json.dumps({"gap_data_dir": str(root)}))
            manager = JobManager(root, chosen)
            manager._generate_run_script(job, "left")
            script, = job.glob('*.sh')
            command = script.read_text()
            self.assertIn('--MaximumExtensionRound unlimited', command)
            self.assertIn('--MaximumExtensionLength 100', command)
            self.assertIn('--no-kmer-filter', command)
            self.assertNotIn('--kmer_filter', command)

    def test_telseeker_part2_defaults_kmer_filter_on_and_allows_disable(self):
        from unittest.mock import patch
        import TelSeekerPart2

        base_argv = ['TelSeekerPart2.py', '--out', '/tmp/out', '--genome', '/tmp/g.fa']
        with patch.object(sys, 'argv', base_argv):
            args = TelSeekerPart2.parse_arguments()
            self.assertTrue(args.kmer_filter)
            self.assertIsNone(args.max_rounds)
            self.assertIsNone(args.max_extension_length)
        with patch.object(sys, 'argv', base_argv + ['--no-kmer-filter']):
            self.assertFalse(TelSeekerPart2.parse_arguments().kmer_filter)
        with patch.object(sys, 'argv', base_argv + ['--kmer_filter']):
            self.assertTrue(TelSeekerPart2.parse_arguments().kmer_filter)
