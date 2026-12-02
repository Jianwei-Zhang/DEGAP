import sys
import ast
import subprocess
import tempfile
import unittest
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
BIN_DIR = REPO_ROOT / "bin"
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

import TelSeekerPart1


def require_part1_api(name):
    if not hasattr(TelSeekerPart1, name):
        raise AssertionError(f"TelSeekerPart1.{name} is required")
    return getattr(TelSeekerPart1, name)


class TeloReadTerminalRatioTests(unittest.TestCase):
    def test_terminal_ratio_detects_forward_telomere_end(self):
        classify = require_part1_api("classify_read_by_terminal_telomere")

        result = classify(
            ("TTAGGG" * 60) + ("C" * 300),
            motif="TTAGGG",
            tel_n=100,
            tel_r=0.6,
            tel_mm=0,
        )

        self.assertTrue(result["passed"])
        self.assertEqual(result["side"], "right")
        self.assertEqual(result["forward_hits"], 60)
        self.assertEqual(result["reverse_hits"], 0)

    def test_terminal_ratio_detects_reverse_complement_telomere_end(self):
        classify = require_part1_api("classify_read_by_terminal_telomere")

        result = classify(
            ("CCCTAA" * 60) + ("G" * 300),
            motif="TTAGGG",
            tel_n=100,
            tel_r=0.6,
            tel_mm=0,
        )

        self.assertTrue(result["passed"])
        self.assertEqual(result["side"], "left")
        self.assertEqual(result["forward_hits"], 0)
        self.assertEqual(result["reverse_hits"], 60)

    def test_terminal_ratio_rejects_internal_telomere_signal(self):
        classify = require_part1_api("classify_read_by_terminal_telomere")

        result = classify(
            ("A" * 600) + ("TTAGGG" * 80) + ("C" * 600),
            motif="TTAGGG",
            tel_n=100,
            tel_r=0.6,
            tel_mm=0,
        )

        self.assertFalse(result["passed"])
        self.assertIsNone(result["side"])

    def test_terminal_scan_slides_one_base_after_a_missed_window(self):
        rotations = set(TelSeekerPart1.motif_rotations("TTAGGG"))
        count_hits = require_part1_api("count_terminal_telomere_hits")

        self.assertEqual(
            count_hits("TTAGGGATAGGGT", rotations, motif_length=6, mismatch=0),
            2,
        )

    def test_terminal_ratio_can_allow_one_mismatch_per_motif_unit(self):
        classify = require_part1_api("classify_read_by_terminal_telomere")

        strict_result = classify("TTAGGA", "TTAGGG", tel_n=1, tel_r=1.0, tel_mm=0)
        tolerant_result = classify("TTAGGA", "TTAGGG", tel_n=1, tel_r=1.0, tel_mm=1)

        self.assertFalse(strict_result["passed"])
        self.assertTrue(tolerant_result["passed"])

    def test_terminal_ratio_reports_both_direction_passes(self):
        classify = require_part1_api("classify_read_by_terminal_telomere")

        result = classify(
            ("CCCTAA" * 3) + ("A" * 20) + ("TTAGGG" * 3),
            "TTAGGG",
            tel_n=3,
            tel_r=1.0,
            tel_mm=0,
        )

        self.assertTrue(result["left_pass"])
        self.assertTrue(result["right_pass"])


class TeloReadWorkerTerminalRatioTests(unittest.TestCase):
    def test_exact_greedy_equivalence(self):
        from itertools import product
        from random import Random
        rng = Random(193)
        for motif in ("A", "AT", "ATA", "TTTAGGG"):
            patterns = set(TelSeekerPart1.motif_rotations(motif))
            for seq in [''.join(s) for s in product('AT', repeat=6)] + [
                    (motif * 11 + 'aN' + ''.join(rng.choices('acgt', k=60))).lower()]:
                i = hits = 0
                while i + len(motif) <= len(seq):
                    found = seq[i:i+len(motif)].upper() in patterns
                    hits += found
                    i += len(motif) if found else 1
                self.assertEqual(TelSeekerPart1.count_terminal_telomere_hits(seq, patterns, len(motif)), hits)

    def test_same_named_mixed_shards_keep_independent_platform_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            extractor = TelSeekerPart1.TeloReadsExtractor(tmp, 'TTAGGG', tel_n=4, tel_r=1.0)
            work = Path(extractor.telo_reads_dir) / 'temp_parallel'
            work.mkdir(parents=True, exist_ok=True)
            for kind in ('hifi', 'ont'):
                path = root / (kind + '_reads_part') / 'chunk-00000001.fa'
                path.parent.mkdir()
                path.write_text('>' + kind + '\n' + 'TTAGGG'*4 + '\n')
            for path in extractor._find_split_files():
                TelSeekerPart1.scan_shard(path, work, 'TTAGGG', 4, 1.0, 0)
            extractor._merge_results()
            self.assertEqual(extractor.stats['total_reads'], 2)
            for kind in ('hifi', 'ont'):
                self.assertEqual(Path(getattr(extractor, 'temp_right_' + kind)).read_text().splitlines()[0], '>' + kind)

    def test_worker_uses_terminal_ratio_without_double_marker_requirement(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            input_file = tmp_path / "reads.fa"
            input_file.write_text(
                ">spaced_forward\n"
                + ("TTAGGG" * 3)
                + ("C" * 200)
                + "\n"
            )

            extractor = TelSeekerPart1.TeloReadsExtractor(
                output_dir=str(tmp_path),
                motif="TTAGGG",
                tel_n=4,
                tel_r=0.5,
                tel_mm=0,
            )
            script_path = extractor._create_processing_script(str(tmp_path))

            result = subprocess.run(
                [sys.executable, script_path, str(input_file)],
                capture_output=True,
                text=True,
            )

            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            left_output = tmp_path / f"left_{input_file.name}"
            self.assertNotIn(">spaced_forward", left_output.read_text())
            right_output = tmp_path / f"right_{input_file.name}"
            self.assertIn(">spaced_forward", right_output.read_text())


class TeloReadCliTerminalRatioTests(unittest.TestCase):
    def test_part1_help_exposes_terminal_ratio_parameters(self):
        result = subprocess.run(
            [sys.executable, str(BIN_DIR / "TelSeekerPart1.py"), "--help"],
            capture_output=True,
            text=True,
        )

        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("--tel-n", result.stdout)
        self.assertIn("--tel-r", result.stdout)
        self.assertIn("--tel-mm", result.stdout)
        self.assertIn("-tn", result.stdout)
        self.assertIn("-tr", result.stdout)
        self.assertIn("-tmm", result.stdout)

    def test_degap_parser_exposes_short_telomere_parameter_names(self):
        tree = ast.parse((BIN_DIR / "DEGAP.py").read_text())
        option_groups = []
        for node in ast.walk(tree):
            if not (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "add_argument"
            ):
                continue
            options = {
                arg.value
                for arg in node.args
                if isinstance(arg, ast.Constant) and isinstance(arg.value, str)
            }
            option_groups.append(options)

        self.assertIn({"-m", "--motif"}, option_groups)
        self.assertIn({"-tn", "--tel-n"}, option_groups)
        self.assertIn({"-tr", "--tel-r"}, option_groups)
        self.assertIn({"-tmm", "--tel-mm"}, option_groups)


if __name__ == "__main__":
    unittest.main()
