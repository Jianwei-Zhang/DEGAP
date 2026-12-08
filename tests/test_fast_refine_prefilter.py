import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pysam
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

import DirectBridge as db
import FamilyTools
import FindExtensionReads as fer_mod
from FindExtensionReads import FindExtensionReads, _extract_candidate_reads_stream
from ReadStore import FaiReadStore


def _dna(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


def _rc(seq):
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _make_finder(root, seed_path, seed_seq, reads_dict, *, flag="left", data_type="hifi",
                 edge=500, thread=2, strict_tools=True, ont_reads_dict=None):
    finder = object.__new__(FindExtensionReads)
    finder.strict_tools = strict_tools
    finder.usedReads = []
    finder.lastRoundUsedReads = []
    finder.selectMappingQuality = 0
    finder.selectAlignmentLength = 500
    finder.selectNMAlignmentLengthratio = 0.1
    finder.readsExtensionLength = 10
    finder.extensionReadsEdge = edge
    base = SimpleNamespace(
        out=str(root),
        data_type=data_type,
        flag=flag,
        edge=edge,
        thread=thread,
        tag="test",
        readsDict=reads_dict,
        ont_readsDict=ont_reads_dict,
        family_mode=strict_tools,
    )
    elongation = SimpleNamespace(roundDir=str(root), base=base)
    finder.roundInput = SimpleNamespace(
        inputSeq=str(seed_path),
        hifiInputSeq=str(seed_path),
        ontInputSeq=str(seed_path),
        inputSeedSequence=SeqRecord(Seq(seed_seq), id="seed", name="seed", description="seed"),
        elongation=elongation,
    )
    return finder


@unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "minimap2 and samtools required")
class FastRefinePrefilterTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def _build_edge_fixture(self):
        rng = random.Random(20261209)
        seed_seq = _dna(rng, 20000)
        seed_path = self.root / "seed.fa"
        seed_path.write_text(f">seed\n{seed_seq}\n")

        reads = {
            # True edge-reaching reads for flag="left" (right end of seed)
            "left_ext_fwd": seed_seq[16000:20000] + _dna(rng, 2000),
            "left_ext_rev": _rc(seed_seq[16200:20000] + _dna(rng, 1800)),
            # True edge-reaching reads for flag="right" (left end of seed)
            "right_ext_fwd": _dna(rng, 2000) + seed_seq[0:4000],
            "right_ext_rev": _rc(_dna(rng, 1800) + seed_seq[0:3800]),
            # Chimeric/split reads whose PRIMARY is interior and SUPPLEMENTARY reaches the edge
            "supp_left_edge": seed_seq[5000:11000] + _dna(rng, 400) + seed_seq[17500:20000] + _dna(rng, 1500),
            "supp_right_edge": _dna(rng, 1500) + seed_seq[0:2500] + _dna(rng, 400) + seed_seq[9000:15000],
            # Strictly interior reads (far from both edges: > 5 kb from either end)
            "interior_1": seed_seq[6000:13000],
            "interior_2": _rc(seed_seq[7000:14000]),
            # Unmapped noise read
            "unmapped_noise": _dna(rng, 4000),
        }
        reads_path = self.root / "reads.fa"
        with reads_path.open("w") as out:
            for rid, seq in reads.items():
                out.write(f">{rid}\n{seq}\n")
        return seed_path, seed_seq, reads_path, reads

    def test_two_pass_equivalence_left_and_right_including_supplementary_and_dropping_interior(self):
        seed_path, seed_seq, reads_path, reads = self._build_edge_fixture()
        store = FaiReadStore(reads_path, directory=self.root)
        self.addCleanup(store.close)

        for flag, expected_supp in (("left", "supp_left_edge"), ("right", "supp_right_edge")):
            with self.subTest(flag=flag):
                dir_1p = self.root / f"one_pass_{flag}"
                dir_2p = self.root / f"two_pass_{flag}"
                dir_1p.mkdir()
                dir_2p.mkdir()

                f1 = _make_finder(dir_1p, seed_path, seed_seq, store, flag=flag, strict_tools=False)
                f2 = _make_finder(dir_2p, seed_path, seed_seq, store, flag=flag, strict_tools=False)

                bam1 = dir_1p / "potential.bam"
                bam2 = dir_2p / "potential.bam"

                with patch.dict(os.environ, {"DEGAP_EDGE_PREFILTER": "0"}, clear=False):
                    _, cmd1, _ = f1._single_process_minimap2(str(reads_path), str(bam1), str(dir_1p / "ext.fa"))
                self.assertNotIn("edge_prefilter(", cmd1)

                with patch.dict(
                    os.environ,
                    {"DEGAP_EDGE_PREFILTER": "1", "DEGAP_EDGE_PREFILTER_MIN_BYTES": "0"},
                    clear=False,
                ):
                    _, cmd2, _ = f2._single_process_minimap2(str(reads_path), str(bam2), str(dir_2p / "ext.fa"))
                self.assertTrue(cmd2.startswith(f"edge_prefilter(flag={flag},pad=2500,min_alen=300) | "))

                with pysam.AlignmentFile(str(bam1), "rb") as af1:
                    qnames1 = {r.query_name for r in af1}
                with pysam.AlignmentFile(str(bam2), "rb") as af2:
                    records2 = list(af2)
                    qnames2 = {r.query_name for r in records2}
                    supp_qnames2 = {r.query_name for r in records2 if r.is_supplementary}

                # Interior reads are mapped in 1-pass BAM, dropped completely by 2-pass pre-filter.
                self.assertIn("interior_1", qnames1)
                self.assertIn("interior_2", qnames1)
                self.assertNotIn("interior_1", qnames2)
                self.assertNotIn("interior_2", qnames2)
                # Supplementary edge read must be retained with its supplementary alignment.
                self.assertIn(expected_supp, qnames2)
                self.assertIn(expected_supp, supp_qnames2)

                # Full downstream filtering + binary search must yield identical extension reads.
                min1 = dir_1p / "min.bam"
                min2 = dir_2p / "min.bam"
                f1.samFilter(str(bam1), str(min1), file_prefix="hifi", mapping_quality=0, alignment_length=500)
                f2.samFilter(str(bam2), str(min2), file_prefix="hifi", mapping_quality=0, alignment_length=500)

                min_ext_bam1, min_ext_fa1 = dir_1p / "min_ext.bam", dir_1p / "min_ext.fa"
                min_ext_bam2, min_ext_fa2 = dir_2p / "min_ext.bam", dir_2p / "min_ext.fa"
                ids_min1 = f1.extensionFinder(str(min1), str(min_ext_bam1), str(min_ext_fa1), file_prefix="hifi")
                ids_min2 = f2.extensionFinder(str(min2), str(min_ext_bam2), str(min_ext_fa2), file_prefix="hifi")
                self.assertGreater(len(ids_min1), 0)
                self.assertEqual(sorted(ids_min2), sorted(ids_min1))

                res1 = f1._binary_search_extension_reads(
                    str(min_ext_bam1), str(dir_1p / "sel.bam"), str(dir_1p / "ext.bam"), str(dir_1p / "ext.fa"), "hifi", 500
                )
                res2 = f2._binary_search_extension_reads(
                    str(min_ext_bam2), str(dir_2p / "sel.bam"), str(dir_2p / "ext.bam"), str(dir_2p / "ext.fa"), "hifi", 500
                )
                self.assertTrue(res1[0])
                self.assertEqual(res2[:5], res1[:5])
                self.assertEqual(sorted(res2[5]), sorted(res1[5]))

    def test_empty_candidates_produce_valid_bam_with_sq_header_and_pass_samfilter(self):
        rng = random.Random(101)
        seed_seq = _dna(rng, 16000)
        seed_path = self.root / "seed.fa"
        seed_path.write_text(f">seed_empty_test\n{seed_seq}\n")

        reads_path = self.root / "interior_only.fa"
        reads_path.write_text(f">interior_read\n{seed_seq[5000:11000]}\n>noise\n{_dna(rng, 3000)}\n")
        store = FaiReadStore(reads_path, directory=self.root)
        self.addCleanup(store.close)

        out_dir = self.root / "empty_cand"
        out_dir.mkdir()
        finder = _make_finder(out_dir, seed_path, seed_seq, store, flag="left", strict_tools=True)
        bam_path = out_dir / "potential.bam"

        with patch.dict(
            os.environ,
            {"DEGAP_EDGE_PREFILTER": "1", "DEGAP_EDGE_PREFILTER_MIN_BYTES": "0"},
            clear=False,
        ):
            aln, cmd, rc = finder._single_process_minimap2(str(reads_path), str(bam_path), str(out_dir / "ext.fa"))

        self.assertEqual(rc, "0")
        self.assertTrue(cmd.startswith("edge_prefilter("))
        self.assertTrue(bam_path.is_file())
        with pysam.AlignmentFile(str(bam_path), "rb") as af:
            af.check_truncation()
            self.assertEqual(list(af.references), ["seed_empty_test"])
            self.assertEqual(list(af.lengths), [16000])
            self.assertEqual(list(af), [])

        filtered_bam = out_dir / "filtered.bam"
        filtered_ids = finder.samFilter(str(bam_path), str(filtered_bam), file_prefix="hifi", mapping_quality=0, alignment_length=500)
        self.assertEqual(filtered_ids, [])
        with pysam.AlignmentFile(str(filtered_bam), "rb") as af:
            af.check_truncation()
            self.assertEqual(list(af.references), ["seed_empty_test"])

    def test_fallback_to_single_pass_below_min_bytes_or_disabled_env(self):
        seed_path, seed_seq, reads_path, _ = self._build_edge_fixture()
        finder = _make_finder(self.root, seed_path, seed_seq, {}, flag="left", strict_tools=True)
        bam_path = self.root / "fallback.bam"

        # 1. File size below DEGAP_EDGE_PREFILTER_MIN_BYTES (default 128 MiB) -> 1-pass fallback
        with (
            patch.dict(os.environ, {"DEGAP_EDGE_PREFILTER": "1"}, clear=False),
            patch.object(finder, "_prefilter_edge_candidate_ids", side_effect=AssertionError("prefilter must not run")),
            patch("FindExtensionReads.mapped_bam", return_value=0) as mock_mb,
        ):
            os.environ.pop("DEGAP_EDGE_PREFILTER_MIN_BYTES", None)
            _, cmd, _ = finder._single_process_minimap2(str(reads_path), str(bam_path), str(self.root / "ext.fa"))
        self.assertNotIn("edge_prefilter(", cmd)
        self.assertEqual(mock_mb.call_count, 1)
        self.assertNotIn("producer", mock_mb.call_args.kwargs)

        # 2. Explicitly disabled via DEGAP_EDGE_PREFILTER in {"0", "false", "off", "no"}
        for disabled in ("0", "false", "OFF", "No"):
            with self.subTest(disabled=disabled):
                with (
                    patch.dict(
                        os.environ,
                        {"DEGAP_EDGE_PREFILTER": disabled, "DEGAP_EDGE_PREFILTER_MIN_BYTES": "0"},
                        clear=False,
                    ),
                    patch.object(finder, "_prefilter_edge_candidate_ids", side_effect=AssertionError("prefilter must not run")),
                    patch("FindExtensionReads.mapped_bam", return_value=0) as mock_mb,
                ):
                    _, cmd, _ = finder._single_process_minimap2(str(reads_path), str(bam_path), str(self.root / "ext.fa"))
                self.assertNotIn("edge_prefilter(", cmd)
                self.assertEqual(mock_mb.call_count, 1)

        # 3. Multi-sequence seed falls back cleanly to 1-pass
        multi_seed = self.root / "multi_seed.fa"
        multi_seed.write_text(f">s1\n{seed_seq[:2000]}\n>s2\n{seed_seq[2000:4000]}\n")
        finder.roundInput.inputSeq = str(multi_seed)
        with (
            patch.dict(
                os.environ,
                {"DEGAP_EDGE_PREFILTER": "1", "DEGAP_EDGE_PREFILTER_MIN_BYTES": "0"},
                clear=False,
            ),
            patch.object(finder, "_prefilter_edge_candidate_ids", side_effect=AssertionError("prefilter must not run")),
            patch("FindExtensionReads.mapped_bam", return_value=0) as mock_mb,
        ):
            _, cmd, _ = finder._single_process_minimap2(str(reads_path), str(bam_path), str(self.root / "ext.fa"))
        self.assertNotIn("edge_prefilter(", cmd)
        self.assertEqual(mock_mb.call_count, 1)

    def test_strict_tools_receipt_reuse_and_tamper_detection(self):
        seed_path, seed_seq, reads_path, _ = self._build_edge_fixture()
        out_dir = self.root / "strict_receipt"
        out_dir.mkdir()
        bam_path = out_dir / "hifi.potential.bam"
        receipt_path = Path(str(bam_path) + ".receipt.json")
        finder = _make_finder(out_dir, seed_path, seed_seq, {}, flag="left", strict_tools=True)

        env = {"DEGAP_EDGE_PREFILTER": "1", "DEGAP_EDGE_PREFILTER_MIN_BYTES": "0"}
        with patch.dict(os.environ, env, clear=False):
            _, cmd1, rc1 = finder._single_process_minimap2(str(reads_path), str(bam_path), str(out_dir / "ext.fa"))
        self.assertEqual(rc1, "0")
        self.assertTrue(bam_path.is_file())
        self.assertTrue(receipt_path.is_file())
        self.assertFalse(list(out_dir.glob(".edge-prefilter-*")))
        self.assertFalse(list(out_dir.glob("*.pending")))

        receipt = json.loads(receipt_path.read_text())
        self.assertEqual(receipt["command"], cmd1)
        self.assertNotIn(".edge-prefilter-", receipt["command"])

        # Second call must hit receipt and skip BOTH Pass 1 and Pass 2 completely.
        with (
            patch.dict(os.environ, env, clear=False),
            patch.object(finder, "_prefilter_edge_candidate_ids", side_effect=AssertionError("Pass 1 must not re-run")),
            patch("FindExtensionReads.mapper_command", side_effect=AssertionError("Pass 2 must not re-run")),
        ):
            _, cmd2, rc2 = finder._single_process_minimap2(str(reads_path), str(bam_path), str(out_dir / "ext.fa"))
        self.assertEqual(rc2, "0")
        self.assertEqual(cmd2, cmd1)

        # Changing input file content must trigger tamper detection.
        orig_seed_bytes = seed_path.read_bytes()
        seed_path.write_text(f">seed\n{'A' + seed_seq[1:]}\n")
        with patch.dict(os.environ, env, clear=False):
            with self.assertRaisesRegex(ValueError, "Completed mapping changed"):
                finder._single_process_minimap2(str(reads_path), str(bam_path), str(out_dir / "ext.fa"))
        seed_path.write_bytes(orig_seed_bytes)

        # Tampering with BAM bytes must trigger tamper detection.
        bam_path.write_bytes(b"corrupted-bam-bytes")
        with patch.dict(os.environ, env, clear=False):
            with self.assertRaisesRegex(ValueError, "Completed mapping changed"):
                finder._single_process_minimap2(str(reads_path), str(bam_path), str(out_dir / "ext.fa"))

    def test_mapped_bam_producer_failure_preserves_existing_bam_and_cleans_pending(self):
        bam = self.root / "existing.bam"
        source = self.root / "src.fa"
        source.write_text(">s\nACGT\n")
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "s", "LN": 4}]}
        with pysam.AlignmentFile(str(bam), "wb", header=header):
            pass
        original_bytes = bam.read_bytes()

        def failing_producer(pending_path):
            Path(pending_path).write_bytes(b"partial-garbage")
            raise subprocess.CalledProcessError(1, "minimap2")

        with self.assertRaises(subprocess.CalledProcessError):
            FamilyTools.mapped_bam(
                "edge_prefilter(flag=left,pad=2500,min_alen=300) | fixture",
                bam,
                [source],
                producer=failing_producer,
            )
        self.assertEqual(bam.read_bytes(), original_bytes)
        self.assertFalse(list(self.root.glob("*.pending")))
        self.assertFalse(Path(str(bam) + ".receipt.json").exists())

    def test_fai_fast_extraction_and_streaming_fasta_fastq_gz_fallback(self):
        seed_path, seed_seq, reads_path, reads = self._build_edge_fixture()
        store = FaiReadStore(reads_path, directory=self.root)
        self.addCleanup(store.close)

        # 1. FaiReadStore fast path (hifi via readsDict, and ont via ont_readsDict)
        for platform, kwargs in (
            ("hifi", {"reads_dict": store, "ont_reads_dict": None, "data_type": "hifi"}),
            ("ont", {"reads_dict": None, "ont_reads_dict": store, "data_type": "mixed"}),
        ):
            with self.subTest(fast_path_platform=platform):
                finder = _make_finder(self.root, seed_path, seed_seq, flag="left", **kwargs)
                out_fa = self.root / f"fai_{platform}.fa"
                with patch("FindExtensionReads._extract_candidate_reads_stream", side_effect=AssertionError("must use FaiReadStore")):
                    n = finder._extract_edge_candidates(str(reads_path), {"left_ext_fwd", "supp_left_edge"}, str(out_fa), platform)
                self.assertEqual(n, 2)
                extracted = dict(db.fasta(out_fa))
                self.assertEqual(set(extracted.keys()), {"left_ext_fwd", "supp_left_edge"})
                self.assertEqual(extracted["left_ext_fwd"], reads["left_ext_fwd"])
                self.assertEqual(extracted["supp_left_edge"], reads["supp_left_edge"])

        # 2. Streaming fallback on wrapped FASTA, .fa.gz, plain FASTQ, and .fq.gz
        wrapped_fa = self.root / "wrapped.fa"
        with wrapped_fa.open("w") as f:
            for rid, seq in reads.items():
                f.write(f">{rid} extra description\n")
                for i in range(0, len(seq), 80):
                    f.write(seq[i : i + 80] + "\n")

        gz_fa = self.root / "wrapped.fa.gz"
        with gzip.open(gz_fa, "wt") as f:
            f.write(wrapped_fa.read_text())

        plain_fq = self.root / "reads.fq"
        with plain_fq.open("w") as f:
            for rid, seq in reads.items():
                # Include '@' in quality string to verify strict 4-line FASTQ parsing
                qual = "@" + ("I" * (len(seq) - 1))
                f.write(f"@{rid} desc\n{seq}\n+\n{qual}\n")

        gz_fq = self.root / "reads.fq.gz"
        with gzip.open(gz_fq, "wt") as f:
            f.write(plain_fq.read_text())

        wanted = {"left_ext_fwd", "left_ext_rev"}
        for label, src_path in (
            ("wrapped_fasta", wrapped_fa),
            ("gzipped_fasta", gz_fa),
            ("plain_fastq", plain_fq),
            ("gzipped_fastq", gz_fq),
        ):
            with self.subTest(stream_format=label):
                out_fa = self.root / f"stream_{label}.fa"
                # Even with FaiReadStore pointing at reads_path, different file triggers streaming fallback
                finder = _make_finder(self.root, seed_path, seed_seq, store, flag="left")
                n = finder._extract_edge_candidates(str(src_path), wanted, str(out_fa), "hifi")
                self.assertEqual(n, 2)
                extracted = dict(db.fasta(out_fa))
                self.assertEqual(set(extracted.keys()), wanted)
                for rid in wanted:
                    self.assertEqual(extracted[rid], reads[rid])

        # End-to-end 2-pass pre-filter directly on .fq.gz input
        out_dir = self.root / "fq_gz_e2e"
        out_dir.mkdir()
        finder = _make_finder(out_dir, seed_path, seed_seq, store, flag="left", strict_tools=False)
        bam_fq = out_dir / "fq.bam"
        with patch.dict(
            os.environ,
            {"DEGAP_EDGE_PREFILTER": "1", "DEGAP_EDGE_PREFILTER_MIN_BYTES": "0"},
            clear=False,
        ):
            finder._single_process_minimap2(str(gz_fq), str(bam_fq), str(out_dir / "ext.fa"))
        with pysam.AlignmentFile(str(bam_fq), "rb") as af:
            qnames = {r.query_name for r in af}
        self.assertIn("left_ext_fwd", qnames)
        self.assertIn("left_ext_rev", qnames)
        self.assertNotIn("interior_1", qnames)

    def test_direct_bridge_pass2_bounds_asm20_dp_and_preserves_other_presets(self):
        rng = random.Random(31415)
        wL = _dna(rng, 5500)
        wR = _dna(rng, 5500)
        r1 = wL + _dna(rng, 800) + wR
        r2 = wL + _dna(rng, 900) + wR
        pool = self.root / "bridge_reads.fa"
        pool.write_text(f">r1\n{r1}\n>r2\n{r2}\n")
        wings = {"g1": (wL, wR)}

        expected_base = ("--secondary=no", "-c", "--eqx")
        expected_asm20 = ("--secondary=no", "-c", "--eqx", "-g", "2000", "-r", "500,2000")

        for platform, expected_by_preset in (
            ("ont", {"map-ont": expected_base, "asm20": expected_asm20}),
            ("hifi", {"map-hifi": expected_base}),
            ("external", {"asm20": expected_asm20}),
        ):
            with self.subTest(platform=platform):
                probe_calls = []
                wave_jobs_seen = []

                orig_verify = db._verify_single_part_target
                orig_wave = db._run_minimap2_wave

                def spy_verify(target_path, count, bases, preset, extra_args, tmp_dir, **kwargs):
                    probe_calls.append((preset, tuple(extra_args)))
                    return orig_verify(target_path, count, bases, preset, extra_args, tmp_dir, **kwargs)

                def spy_wave(jobs, *args, **kwargs):
                    for job in jobs:
                        wave_jobs_seen.append((job[0], job[4], tuple(job[5])))
                    return orig_wave(jobs, *args, **kwargs)

                # Lower QUERY_CHUNK_MIN_BASES temporarily so _is_single_part is exercised for Pass 2 too
                with (
                    patch.object(db, "QUERY_CHUNK_MIN_BASES", 1000),
                    patch.object(db, "_verify_single_part_target", side_effect=spy_verify),
                    patch.object(db, "_run_minimap2_wave", side_effect=spy_wave),
                ):
                    found = db.scan(pool, wings, platform, 500, 200000, 4, self.root, parallel=True)

                self.assertEqual(len(found["g1"]), 2)
                p2_jobs = [item for item in wave_jobs_seen if ".pass2." in item[0]]
                self.assertTrue(p2_jobs)
                for attempt, preset, extra in p2_jobs:
                    self.assertEqual(extra, expected_by_preset[preset], msg=f"{attempt} had {extra}")

                # Verify _is_single_part probed Pass 2 with the exact same per-preset extra_args tuple
                p2_probes = [item for item in probe_calls if "-c" in item[1]]
                self.assertTrue(p2_probes)
                for preset, extra in p2_probes:
                    self.assertEqual(extra, expected_by_preset[preset])

    def test_terminal_n_runs_filtered_by_part2_and_skipped_by_direct_bridge(self):
        from AutoGapfillerPart2 import GapDetector

        rng = random.Random(20261209)
        left_flank = _dna(rng, 4000)
        right_flank = _dna(rng, 4000)
        genome = self.root / "terminal_n.fa"
        # Leading 100-N run (left_len=0), one valid internal 100-N gap, and trailing 100-N run (right_len=0)
        genome.write_text(f">chrT\n{'N'*100}{left_flank}{'N'*100}{right_flank}{'N'*100}\n")

        out_dir = self.root / "gap_det"
        (out_dir / "01.reads_preprocessor").mkdir(parents=True)
        (out_dir / "01.reads_preprocessor" / "preprocessing_config.json").write_text(
            json.dumps({"hifi_stats": {"SeedLength": 1000}})
        )
        det = GapDetector(genome_file=str(genome), output_dir=str(out_dir))
        det.detect()

        self.assertEqual(len(det.filtered_gaps), 1)
        only_gap = det.filtered_gaps[0]
        self.assertEqual(only_gap["start"], 4101)
        self.assertEqual(only_gap["end"], 4200)
        self.assertGreater(only_gap["left_len"], 0)
        self.assertGreater(only_gap["right_len"], 0)
        self.assertEqual(len(list((out_dir / "02.gap_detection" / "gapData").glob("*.fasta"))), 2)

        # Defensive check: DirectBridge.batch_plan & batch_read_plan skip a job missing seqleft.fasta
        bad_dir = self.root / "job_no_left"
        bad_dir.mkdir()
        (bad_dir / "seqright.fasta").write_text(f">r\n{right_flank}\n")
        good_dir = self.root / "job_good"
        good_dir.mkdir()
        (good_dir / "seqleft.fasta").write_text(f">l\n{left_flank}\n")
        (good_dir / "seqright.fasta").write_text(f">r\n{right_flank}\n")
        jobs = [
            {"job_name": "chrT.0.bidirectional", "job_dir": str(bad_dir)},
            {"job_name": "chrT.1.bidirectional", "job_dir": str(good_dir)},
        ]
        pool = self.root / "ext_pool.fa"
        pool.write_text(f">c1\n{left_flank + _dna(rng, 100) + right_flank}\n")
        preproc = self.root / "preproc"
        (preproc / "processed_reads").mkdir(parents=True)
        (preproc / "processed_reads" / "hifi_reads.fa").write_text(
            f">r1\n{left_flank + _dna(rng, 100) + right_flank}\n"
        )
        closed = db.batch_plan(jobs, pool, 500, 20000, 2, self.root, parallel=False)
        self.assertIn("chrT.1.bidirectional", closed)
        self.assertFalse((bad_dir / "bridge-input.json").exists())
        self.assertTrue((good_dir / "bridge-input.json").exists())

        db.batch_read_plan(jobs, preproc, 500, 20000, 2, self.root, parallel=False)
        self.assertFalse((bad_dir / "read-bridge-plan.json").exists())
        self.assertTrue((good_dir / "read-bridge-plan.json").exists())


if __name__ == "__main__":
    unittest.main()
