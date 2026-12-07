import argparse
from pathlib import Path
import os
import subprocess
import sys
import tempfile
from types import SimpleNamespace as NS
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from GapFillDefaults import add_options, format_options, use_kmers
from FindExtensionReads import FindExtensionReads


class AdaptiveTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.full = self.root / "parent.fa"
        self.full.write_text(">parent\nACGT\n")
        self.candidate = self.root / "candidates.fa"
        self.finder = object.__new__(FindExtensionReads)
        f = self.finder
        f.strict_tools = True
        f.kmer_num = 3
        f.kmer_size = 5
        f.roundInput = NS(
            inputSeq="seed",
            hifiInputSeq="hifi.seed",
            ontInputSeq="ont.seed",
            elongation=NS(
                roundDir=str(self.root),
                base=NS(
                    data_type="mixed",
                    tag="left",
                    flag="left",
                    ont_reads=str(self.full),
                    thread=1,
                    kmer_filter=True,
                ),
            ),
        )
        f.ont_extensionReads = str(self.root / "ont.extension.fa")

    def test_both_primary_platforms_and_mixed_second_leg(self):
        f = self.finder
        for platform in ("hifi", "ont", "mixed"):
            for count in (0, 1, 2, 3):
                f.roundInput.elongation.base.data_type = platform
                self.candidate.write_text("".join(f">c{i}\nT\n" for i in range(count)))
                candidate = str(self.candidate) if count else None
                with (
                    patch.object(f, "_get_reads_path", return_value=str(self.full)),
                    patch.object(f, "_single_process_minimap2", return_value="mapped") as mapper,
                    patch.object(f, "kmerfilter", return_value=candidate),
                    patch.object(f, "samFilter", return_value=[]),
                ):
                    if platform == "mixed":
                        f._ont_screen_result = candidate
                        f.processONTExtensionReads()
                        self.assertEqual(mapper.call_args.kwargs["platform"], "ont")
                    else:
                        self.assertEqual(f.minimap2(), "mapped")
                    self.assertEqual(
                        mapper.call_args.args[0], str(self.full if count < 3 else self.candidate)
                    )
        for log in ("kmer_filtering.log", "round.log"):
            text = (self.root / log).read_text()
            self.assertIn("kmer_fallback_reason=kmerFilterNoReads", text)
            self.assertIn("kmer_fallback_reason=fewer_than_3_candidates platform=ont", text)

    def test_opt_out_and_errors(self):
        f = self.finder
        with patch.dict(os.environ, DEGAP_NO_KMER_FALLBACK="1"):
            self.assertIsNone(f._candidate_pool(None, "hifi"))
            self.assertFalse((self.root / "round.log").exists())
        with self.assertRaises(FileNotFoundError):
            f._candidate_pool(self.candidate, "ont")
        with patch.object(f, "kmerfilter", side_effect=subprocess.CalledProcessError(2, "rg")):
            with self.assertRaises(subprocess.CalledProcessError):
                f.minimap2()

    def test_inclusive_per_platform_threshold_and_cli(self):
        p = argparse.ArgumentParser()
        add_options(p, p, gapfill=True)
        gb = self.full.stat().st_size / 2**30
        for argv, want in [
            ([], True),
            (["--no-kmer-filter"], False),
            (["--kmer_filter"], True),
            (["--kmer-mode", "off"], False),
            (["--kmer-mode", "on"], True),
            (["--kmer-mode", "auto", "--kmer-auto-max-gb", str(gb)], False),
            (["--kmer-mode", "auto", "--kmer-auto-max-gb", "0"], True),
        ]:
            options = vars(p.parse_args(argv))
            self.assertEqual(use_kmers(options, self.full), want)
            self.assertEqual(
                options, vars(p.parse_args([v for pair in format_options(options) for v in pair]))
            )

    def test_missing_bound_working_pool_raises_instead_of_parent_fallback(self):
        f = self.finder
        processed = self.root / "processed_reads"
        processed.mkdir()
        (processed / "hifi_reads.fa").write_text(">h\nACGT\n")
        (processed / "ont_reads.fa").write_text(">o\nACGT\n")
        f.roundInput.elongation.base.out = str(self.root)
        f.roundInput.elongation.base.reads_info = {
            "working_hifi": str(self.root / "read-subtraction/hifi/filtered_hifi.fa"),
            "working_ont": str(self.root / "read-subtraction/ont/filtered_ont.fa"),
        }
        for platform in ("hifi", "ont"):
            with self.subTest(platform=platform):
                with self.assertRaises(FileNotFoundError):
                    f._get_reads_path(platform)
                with self.assertRaises(FileNotFoundError):
                    f._candidate_pool(None, platform)

    def test_tool_io_errors_propagate_outside_family_mode(self):
        f = self.finder
        f.strict_tools = False
        f.roundInput.elongation.base.edge = 20
        f.roundInput.elongation.base.kmer_filter = False
        f.roundInput.elongation.base.out = str(self.root)
        f.roundInput.elongation.base.reads_info = {
            "working_hifi": str(self.full),
            "working_ont": str(self.full),
        }
        bam = self.root / "aln.bam"
        bam.write_bytes(b"")
        f.potentialExtensionReadsAln = str(bam)

        # Direct fine-filter probe: samFilter OSError must NOT become 0 outside family mode.
        for platform in ("hifi", "ont"):
            with patch.object(f, "samFilter", side_effect=OSError("disk error")):
                with self.assertRaises(OSError):
                    f._test_params_quick(str(bam), platform, 0, 500, 10)
            with patch.object(f, "samFilter", side_effect=subprocess.CalledProcessError(1, "samtools")):
                with self.assertRaises(subprocess.CalledProcessError):
                    f._test_params_quick(str(bam), platform, 0, 500, 10)

        # minimumExtensionReads: extensionFinder OSError must propagate outside family mode.
        with (
            patch.object(f, "samFilter", return_value=["r1"]),
            patch.object(f, "extensionFinder", side_effect=OSError("bam read error")),
        ):
            (self.root / "hifi.minimumThresholdReads.left.bam").write_bytes(b"")
            with self.assertRaises(OSError):
                f.minimumExtensionReads()

        # processONTExtensionReads: binary-search samFilter OSError must propagate outside family mode.
        with (
            patch.object(f, "_single_process_minimap2", return_value=(str(bam), "cmd", "ok")),
            patch.object(f, "samFilter", side_effect=[["r1"], OSError("ont filter io error")]),
        ):
            with self.assertRaises(OSError):
                f.processONTExtensionReads()
