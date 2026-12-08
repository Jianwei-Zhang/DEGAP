"""Tests for global genome-driven default ReadSubtraction, hidden CLI flags, and gapfiller target-flank protection."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import runpy
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

REPO_ROOT = Path(__file__).resolve().parents[1]
BIN = REPO_ROOT / "bin"
if str(BIN) not in sys.path:
    sys.path.insert(0, str(BIN))

import AutoGapfiller
import AutoGapfillerPart1
import AutoGapfillerPart2
import AutoGapfillerPart3
import DirectBridge
import GapFillDefaults
import GapFiller
import ReadSubtraction as sub
import TelSeeker
from FamilyTools import content_hash
from ReadStore import FaiReadStore


def _write_fake_seqkit(directory: Path) -> Path:
    """Create a tiny Python seqkit shim supporting `stats -T`, `fq2fa`, and `split2` for local tests."""
    shim = directory / "seqkit"
    shim.write_text(
        "#!/usr/bin/env python3\n"
        "import gzip, math, os, shutil, sys\n"
        "from pathlib import Path\n"
        "cmd = sys.argv[1] if len(sys.argv) > 1 else ''\n"
        "def iter_records(path):\n"
        "    op = gzip.open if str(path).lower().endswith('.gz') else open\n"
        "    with op(path, 'rt') as fh:\n"
        "        first = fh.read(1)\n"
        "        fh.seek(0)\n"
        "        if first == '@':\n"
        "            while True:\n"
        "                h = fh.readline()\n"
        "                if not h:\n"
        "                    break\n"
        "                seq = fh.readline().strip()\n"
        "                fh.readline()\n"
        "                fh.readline()\n"
        "                yield h[1:].strip(), seq\n"
        "        elif first == '>':\n"
        "            hdr, parts = None, []\n"
        "            for line in fh:\n"
        "                if line.startswith('>'):\n"
        "                    if hdr is not None:\n"
        "                        yield hdr, ''.join(parts)\n"
        "                    hdr = line[1:].strip()\n"
        "                    parts = []\n"
        "                else:\n"
        "                    parts.append(line.strip())\n"
        "            if hdr is not None:\n"
        "                yield hdr, ''.join(parts)\n"
        "if cmd == 'stats':\n"
        "    target = [a for a in sys.argv[2:] if not a.startswith('-')][0]\n"
        "    lens = [len(s) for _, s in iter_records(target)]\n"
        "    n = len(lens)\n"
        "    tot = sum(lens)\n"
        "    mn = min(lens) if lens else 0\n"
        "    mx = max(lens) if lens else 0\n"
        "    avg = (tot / n) if n else 0.0\n"
        "    print('file\\tformat\\ttype\\tnum_seqs\\tsum_len\\tmin_len\\tavg_len\\tmax_len')\n"
        "    print(f'{target}\\tFASTA\\tDNA\\t{n}\\t{tot}\\t{mn}\\t{avg:.1f}\\t{mx}')\n"
        "elif cmd == 'fq2fa':\n"
        "    out_path = None\n"
        "    inputs = []\n"
        "    i = 2\n"
        "    while i < len(sys.argv):\n"
        "        if sys.argv[i] == '-o':\n"
        "            out_path = sys.argv[i + 1]\n"
        "            i += 2\n"
        "        elif sys.argv[i].startswith('-'):\n"
        "            i += 1\n"
        "        else:\n"
        "            inputs.append(sys.argv[i])\n"
        "            i += 1\n"
        "    out = open(out_path, 'w') if out_path else sys.stdout\n"
        "    try:\n"
        "        for p in inputs:\n"
        "            for h, s in iter_records(p):\n"
        "                out.write(f'>{h}\\n{s}\\n')\n"
        "    finally:\n"
        "        if out_path:\n"
        "            out.close()\n"
        "elif cmd in ('split', 'split2'):\n"
        "    out_dir = None\n"
        "    inputs = []\n"
        "    i = 2\n"
        "    while i < len(sys.argv):\n"
        "        if sys.argv[i] in ('-O', '-s', '-j', '-p', '-l', '-w', '--out-dir', '--by-size'):\n"
        "            if sys.argv[i] in ('-O', '--out-dir'):\n"
        "                out_dir = sys.argv[i + 1]\n"
        "            i += 2\n"
        "        elif sys.argv[i].startswith('-'):\n"
        "            i += 1\n"
        "        else:\n"
        "            inputs.append(sys.argv[i])\n"
        "            i += 1\n"
        "    Path(out_dir).mkdir(parents=True, exist_ok=True)\n"
        "    src = Path(inputs[0])\n"
        "    shutil.copyfile(src, Path(out_dir) / f'{src.stem}.part_001.fasta')\n"
        "else:\n"
        "    sys.exit(1)\n"
    )
    shim.chmod(0o755)
    return shim


class GapfillerGenomeReadSubTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.shim_dir = self.root / "shim_bin"
        self.shim_dir.mkdir()
        _write_fake_seqkit(self.shim_dir)

    def _with_seqkit_path(self, extra_dir=None):
        parts = [str(self.shim_dir)]
        if extra_dir is not None:
            parts.insert(0, str(extra_dir))
        parts.append(os.environ["PATH"])
        return patch.dict(os.environ, PATH=os.pathsep.join(parts))

    def _make_fake_minimap2(self, baseline: Path, paf_file: Path, *, name="fake_mm2"):
        mm_dir = self.root / name
        mm_dir.mkdir(exist_ok=True)
        lengths, _ = sub.targets(baseline)
        n_seq = len(lengths)
        total_bp = sum(lengths.values())
        path = mm_dir / "minimap2"
        path.write_text(
            '#!/bin/sh\n'
            'if [ "$1" = --version ]; then echo fixture; exit 0; fi\n'
            f'echo "[M::main] loaded/built the index for {n_seq} target sequence(s)" >&2\n'
            f'echo "[M::mm_idx_stat] kmer size: 19; skip: 19; is_hpc: 0; #seq: {n_seq}" >&2\n'
            f'echo "[M::mm_idx_stat::0.001*1.00] distinct minimizers: 10; total length: {total_bp}" >&2\n'
            f'cat "{paf_file}"\n'
        )
        path.chmod(0o755)
        return mm_dir

    def _run_degap_cli(self, argv, *, patch_runner=None, extra_bin=None):
        with self._with_seqkit_path(extra_bin), patch.object(sys, "argv", ["DEGAP.py", *argv]):
            if patch_runner is not None:
                obj, attr = patch_runner
                with patch.object(obj, attr, autospec=True) as mock_call:
                    ns = runpy.run_path(str(BIN / "DEGAP.py"))
                    for h in (ns.get("handles") or {}).values():
                        if hasattr(h, "close"):
                            h.close()
                    return ns, mock_call
            ns = runpy.run_path(str(BIN / "DEGAP.py"))
            for h in (ns.get("handles") or {}).values():
                if hasattr(h, "close"):
                    h.close()
            return ns, None

    def test_help_and_docs_hide_read_subtraction_and_document_gapfiller_genome(self):
        for script in ("DEGAP.py", "AutoGapfiller.py", "AutoGapfillerPart1.py", "AutoGapfillerPart3.py"):
            with self.subTest(script=script):
                res = subprocess.run(
                    [sys.executable, str(BIN / script), "--help"],
                    capture_output=True,
                    text=True,
                    check=True,
                )
                combined = res.stdout + res.stderr
                self.assertNotIn("--read-subtraction", combined)
                if script == "DEGAP.py":
                    self.assertIn("-g | --genome", combined)
                    gap_section = combined.split("gapfiller mode:", 1)[1].split("telseeker mode:", 1)[0]
                    self.assertIn("-g | --genome", gap_section)
        for doc in ("README.md", "README_zh.md"):
            text = (REPO_ROOT / doc).read_text()
            self.assertNotIn("--read-subtraction", text)
            self.assertIn("-g/--genome", text)

    def test_resolve_read_subtraction_policy_matrix(self):
        self.assertEqual(GapFillDefaults.resolve_read_subtraction(True), "auto")
        self.assertEqual(GapFillDefaults.resolve_read_subtraction(False), "off")
        self.assertEqual(GapFillDefaults.resolve_read_subtraction(True, explicit="off"), "off")
        self.assertEqual(GapFillDefaults.resolve_read_subtraction(True, explicit="shadow"), "shadow")
        self.assertEqual(GapFillDefaults.resolve_read_subtraction(False, explicit="auto"), "auto")
        self.assertEqual(GapFillDefaults.resolve_read_subtraction(True, has_depth_filter=True), "off")
        self.assertEqual(GapFillDefaults.resolve_read_subtraction(True, has_pre_subtracted=True), "off")

    def test_missing_or_empty_genome_fails_cleanly_in_gapfiller_mode(self):
        left = self.root / "left.fa"
        right = self.root / "right.fa"
        reads = self.root / "reads.fa"
        empty = self.root / "empty.fa"
        subdir = self.root / "a_dir"
        left.write_text(">L\n" + "ACGT" * 50 + "\n")
        right.write_text(">R\n" + "TGCA" * 50 + "\n")
        reads.write_text(">r1\n" + "ACGT" * 50 + "\n")
        empty.write_text("")
        subdir.mkdir()

        for label, bad_genome in (
            ("missing", self.root / "does_not_exist.fa"),
            ("empty", empty),
            ("directory", subdir),
        ):
            with self.subTest(label=label):
                res = subprocess.run(
                    [
                        sys.executable,
                        str(BIN / "DEGAP.py"),
                        "--mode",
                        "gapfiller",
                        "--seqleft",
                        str(left),
                        "--seqright",
                        str(right),
                        "--hifi",
                        str(reads),
                        "-g",
                        str(bad_genome),
                        "-o",
                        str(self.root / f"out_{label}"),
                    ],
                    capture_output=True,
                    text=True,
                )
                self.assertNotEqual(res.returncode, 0)
                self.assertIn("--genome file doesn't exist or is empty", res.stderr)

    def test_gapfiller_genome_auto_enables_for_hifi_ont_mixed_and_wires_tandem_baseline(self):
        genome = self.root / "genome.fa"
        genome.write_text(">chr1\n" + "C" * 800_000 + "\n")
        left = self.root / "left.fa"
        right = self.root / "right.fa"
        left.write_text(">L\n" + "A" * 500 + "\n")
        right.write_text(">R\n" + "T" * 500 + "\n")
        hifi = self.root / "hifi.fa"
        ont = self.root / "ont.fq"
        hifi.write_text(">inside\n" + "C" * 10_000 + "\n>keep\n" + "G" * 500 + "\n")
        ont.write_text("@inside\n" + "C" * 10_000 + "\n+\n" + "I" * 10_000 + "\n@keep\n" + "G" * 500 + "\n+\n" + "I" * 500 + "\n")
        paf = self.root / "reads.paf"
        paf.write_text(
            "inside\t10000\t0\t10000\t+\tchr1\t800000\t400000\t410000\t9990\t10000\t60\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n"
        )
        mm_dir = self._make_fake_minimap2(genome, paf)

        cases = [
            ("hifi_short_g", ["-g", str(genome), "--hifi", str(hifi)], ("hifi",)),
            ("ont_long_genome", ["--genome", str(genome), "--ont", str(ont)], ("ont",)),
            ("mixed", ["-g", str(genome), "--hifi", str(hifi), "--ont", str(ont)], ("hifi", "ont")),
        ]
        for label, extra_args, platforms in cases:
            with self.subTest(label=label):
                out = self.root / f"out_{label}"
                argv = [
                    "--mode",
                    "gapfiller",
                    "--seqleft",
                    str(left),
                    "--seqright",
                    str(right),
                    "--no-kmer-filter",
                    "--remove",
                    "3",
                    "-t",
                    "1",
                    "-o",
                    str(out),
                    *extra_args,
                ]
                ns, call = self._run_degap_cli(argv, patch_runner=(GapFiller, "GapFiller"), extra_bin=mm_dir)
                self.assertEqual(ns["routing"]["read_subtraction"], "auto")
                self.assertEqual(call.call_args.kwargs["tandem_baseline"], str(genome))
                for kind in platforms:
                    receipt_path = out / "read-subtraction" / kind / "read-subtraction.json"
                    self.assertTrue(receipt_path.is_file())
                    receipt = json.loads(receipt_path.read_text())
                    self.assertEqual(receipt["mode"], "auto")
                    self.assertEqual(receipt["counts"]["subtracted"], 1)
                    self.assertEqual(
                        Path(ns["original_reads_info"]["working_" + kind]).name,
                        f"filtered_{kind}.fa",
                    )

    def test_gapfiller_without_genome_and_explicit_overrides_and_telseeker_ctglinker_defaults(self):
        genome = self.root / "genome.fa"
        genome.write_text(">chr1\n" + "C" * 800_000 + "\n")
        left = self.root / "left.fa"
        right = self.root / "right.fa"
        ctg = self.root / "ctg.fa"
        reads = self.root / "hifi.fa"
        left.write_text(">L\n" + "A" * 500 + "\n")
        right.write_text(">R\n" + "T" * 500 + "\n")
        ctg.write_text(">c1\n" + "A" * 500 + "\n")
        reads.write_text(">inside\n" + "C" * 10_000 + "\n>keep\n" + "G" * 500 + "\n")
        paf = self.root / "reads.paf"
        paf.write_text(
            "inside\t10000\t0\t10000\t+\tchr1\t800000\t400000\t410000\t9990\t10000\t60\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n"
        )
        mm_dir = self._make_fake_minimap2(genome, paf)

        # 1. Standalone gapfiller WITHOUT --genome stays read_subtraction='off' and tandem_baseline=None
        out_no_g = self.root / "no_genome"
        ns, call = self._run_degap_cli(
            [
                "--mode", "gapfiller", "--seqleft", str(left), "--seqright", str(right),
                "--hifi", str(reads), "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(out_no_g),
            ],
            patch_runner=(GapFiller, "GapFiller"),
            extra_bin=mm_dir,
        )
        self.assertNotIn("read_subtraction", ns["routing"])
        self.assertFalse((out_no_g / "read-subtraction").exists())
        self.assertIsNone(call.call_args.kwargs["tandem_baseline"])

        # 2. Explicit --read-subtraction off overrides -g default while keeping tandem_baseline wired
        out_off = self.root / "explicit_off"
        ns, call = self._run_degap_cli(
            [
                "--mode", "gapfiller", "-g", str(genome), "--read-subtraction", "off",
                "--seqleft", str(left), "--seqright", str(right),
                "--hifi", str(reads), "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(out_off),
            ],
            patch_runner=(GapFiller, "GapFiller"),
            extra_bin=mm_dir,
        )
        self.assertEqual(ns["routing"]["read_subtraction"], "off")
        self.assertFalse((out_off / "read-subtraction").exists())
        self.assertEqual(call.call_args.kwargs["tandem_baseline"], str(genome))

        # 3. Explicit --read-subtraction shadow overrides -g default (audits only, returns full parent)
        out_shadow = self.root / "explicit_shadow"
        ns, _ = self._run_degap_cli(
            [
                "--mode", "gapfiller", "-g", str(genome), "--read-subtraction", "shadow",
                "--seqleft", str(left), "--seqright", str(right),
                "--hifi", str(reads), "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(out_shadow),
            ],
            patch_runner=(GapFiller, "GapFiller"),
            extra_bin=mm_dir,
        )
        self.assertEqual(ns["routing"]["read_subtraction"], "shadow")
        rec = json.loads((out_shadow / "read-subtraction/hifi/read-subtraction.json").read_text())
        self.assertEqual(rec["mode"], "shadow")
        self.assertEqual(rec["counts"]["output_reads"], 2)
        self.assertEqual(Path(ns["original_reads_info"]["working_hifi"]).name, "hifi_reads.fa")

        # 4. --tandem-baseline alone (without --genome) keeps read_subtraction='off'
        out_tb = self.root / "tandem_only"
        ns, call = self._run_degap_cli(
            [
                "--mode", "gapfiller", "--tandem-baseline", str(genome),
                "--seqleft", str(left), "--seqright", str(right),
                "--hifi", str(reads), "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(out_tb),
            ],
            patch_runner=(GapFiller, "GapFiller"),
            extra_bin=mm_dir,
        )
        self.assertNotIn("read_subtraction", ns["routing"])
        self.assertFalse((out_tb / "read-subtraction").exists())
        self.assertEqual(call.call_args.kwargs["tandem_baseline"], str(genome))

        # 5. DEGAP.py --mode telseeker --genome defaults to read_subtraction='auto' and respects 'off'
        out_tel = self.root / "telseeker_auto"
        ns, _ = self._run_degap_cli(
            [
                "--mode", "telseeker", "-g", str(genome), "--motif", "TTAGGG", "-e", "chr1.R",
                "--hifi", str(reads), "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(out_tel),
            ],
            patch_runner=(TelSeeker.TelSeeker, "run"),
            extra_bin=mm_dir,
        )
        self.assertEqual(ns["routing"]["read_subtraction"], "auto")
        self.assertTrue((out_tel / "read-subtraction/hifi/read-subtraction.json").is_file())

        out_tel_off = self.root / "telseeker_off"
        ns, _ = self._run_degap_cli(
            [
                "--mode", "telseeker", "-g", str(genome), "--motif", "TTAGGG", "-e", "chr1.R",
                "--read-subtraction", "off",
                "--hifi", str(reads), "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(out_tel_off),
            ],
            patch_runner=(TelSeeker.TelSeeker, "run"),
            extra_bin=mm_dir,
        )
        self.assertEqual(ns["routing"]["read_subtraction"], "off")
        self.assertFalse((out_tel_off / "read-subtraction").exists())

        # 6. DEGAP.py --mode ctglinker with -g defaults to 'auto', without -g stays 'off'
        import CtgLinker
        out_ctg_g = self.root / "ctglinker_auto"
        with patch("CtgLinkerCheck.CtgLinkerCheck"), patch("CtgLinkerVisualizer.CtgLinkerVisualizer"):
            ns, _ = self._run_degap_cli(
                [
                    "--mode", "ctglinker", "--ctgseq", str(ctg), "-g", str(genome),
                    "--hifi", str(reads), "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(out_ctg_g),
                ],
                patch_runner=(CtgLinker, "CtgLinker"),
                extra_bin=mm_dir,
            )
        self.assertEqual(ns["routing"]["read_subtraction"], "auto")
        self.assertTrue((out_ctg_g / "read-subtraction/hifi/read-subtraction.json").is_file())

        out_ctg_nog = self.root / "ctglinker_off"
        with patch("CtgLinkerCheck.CtgLinkerCheck"), patch("CtgLinkerVisualizer.CtgLinkerVisualizer"):
            ns, _ = self._run_degap_cli(
                [
                    "--mode", "ctglinker", "--ctgseq", str(ctg),
                    "--hifi", str(reads), "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(out_ctg_nog),
                ],
                patch_runner=(CtgLinker, "CtgLinker"),
                extra_bin=mm_dir,
            )
        self.assertNotIn("read_subtraction", ns["routing"])
        self.assertFalse((out_ctg_nog / "read-subtraction").exists())

    def test_genome_with_legacy_depth_filter_stays_compatible_and_explicit_conflict_still_fails(self):
        genome = self.root / "genome.fa"
        genome.write_text(">chr1\n" + "C" * 800_000 + "\n")
        left = self.root / "left.fa"
        right = self.root / "right.fa"
        reads = self.root / "hifi.fa"
        left.write_text(">L\n" + "A" * 500 + "\n")
        right.write_text(">R\n" + "T" * 500 + "\n")
        reads.write_text(">r1\n" + "C" * 500 + "\n")
        filtered = self.root / "depth_filtered.fa"
        filtered.write_text(">r1\n" + "C" * 500 + "\n")

        class FakeSelect:
            def __init__(self, *args, **kwargs):
                self.readFile = str(filtered)
                self.ont_readFile = str(filtered)

        # -g + --filterDepthHifi without explicit --read-subtraction runs legacy depth filter cleanly
        out_depth = self.root / "depth_ok"
        with patch("selectRawReads.selectRawReads", FakeSelect):
            ns, _ = self._run_degap_cli(
                [
                    "--mode", "gapfiller", "-g", str(genome),
                    "--seqleft", str(left), "--seqright", str(right),
                    "--hifi", str(reads), "--filterDepthHifi", "0.3",
                    "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(out_depth),
                ],
                patch_runner=(GapFiller, "GapFiller"),
            )
        self.assertNotIn("read_subtraction", ns["routing"])
        self.assertFalse((out_depth / "read-subtraction").exists())

        # AutoGapfillerPart1 with baseline + filterDepthHifi without explicit read_subtraction also stays compatible
        pre = AutoGapfillerPart1.ReadsPreprocessor(self.root / "pre_depth", filterDepthHifi=0.3)
        with self._with_seqkit_path(), patch.object(pre, "_apply_depth_filter", return_value=(filtered, None)):
            res = pre.process(hifi_reads=[str(reads)], routing={"baseline": str(genome), "kmer_filter": False})
        self.assertEqual(res["read_subtraction"], "off")
        self.assertFalse((pre.output_dir / "read-subtraction").exists())

        # Explicit --read-subtraction auto/shadow + --filterDepthHifi MUST still fail closed
        for mode in ("auto", "shadow"):
            with self.subTest(mode=mode):
                proc = subprocess.run(
                    [
                        sys.executable, str(BIN / "DEGAP.py"),
                        "--mode", "gapfiller", "-g", str(genome),
                        "--seqleft", str(left), "--seqright", str(right),
                        "--hifi", str(reads), "--filterDepthHifi", "0.3",
                        "--read-subtraction", mode, "-o", str(self.root / f"conflict_{mode}"),
                    ],
                    capture_output=True,
                    text=True,
                )
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("not both", proc.stderr)
                with self.assertRaisesRegex(ValueError, "not both"):
                    AutoGapfillerPart1.ReadsPreprocessor(
                        self.root / f"pre_conflict_{mode}", filterDepthHifi=0.3
                    ).process(
                        hifi_reads=[str(reads)],
                        routing={"baseline": str(genome), "read_subtraction": mode, "kmer_filter": False},
                    )

    def test_pre_subtracted_prepared_inputs_never_double_subtract_in_degap_or_autogapfiller(self):
        genome = self.root / "genome.fa"
        genome.write_text(">chr1\n" + "C" * 800_000 + "\n")
        parent = self.root / "parent.fa"
        parent.write_text(">drop_long\n" + "C" * 10_000 + "\n>keep_short\n" + "A" * 400 + "\n")
        paf = self.root / "parent.paf"
        paf.write_text(
            "drop_long\t10000\t0\t10000\t+\tchr1\t800000\t400000\t410000\t9990\t10000\t60\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n"
        )
        mm_dir = self._make_fake_minimap2(genome, paf)
        sub_dir = self.root / "pre_sub"
        with self._with_seqkit_path(mm_dir):
            filtered = Path(sub.run(parent, genome, "hifi", sub_dir, mode="auto"))
        manifest = sub_dir / "read-subtraction.json"

        left = self.root / "left.fa"
        right = self.root / "right.fa"
        left.write_text(">L\n" + "A" * 400 + "\n")
        right.write_text(">R\n" + "T" * 400 + "\n")

        # Standalone DEGAP.py --mode gapfiller -g genome.fa with pre-subtracted manifest (NO --read-subtraction flag!)
        out_degap = self.root / "degap_presub"
        ns, _ = self._run_degap_cli(
            [
                "--mode", "gapfiller", "-g", str(genome),
                "--seqleft", str(left), "--seqright", str(right),
                "--prepared-hifi-fasta", str(filtered),
                "--prepared-hifi-manifest", str(manifest),
                "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(out_degap),
            ],
            patch_runner=(GapFiller, "GapFiller"),
            extra_bin=mm_dir,
        )
        self.assertNotIn("read_subtraction", ns["routing"])
        self.assertFalse((out_degap / "read-subtraction").exists())
        self.assertIn("MaxLength\t10000", (out_degap / "HiFi.reads.stat").read_text())

        # Explicit --read-subtraction auto on pre-subtracted manifest MUST still fail closed
        proc = subprocess.run(
            [
                sys.executable, str(BIN / "DEGAP.py"),
                "--mode", "gapfiller", "-g", str(genome),
                "--seqleft", str(left), "--seqright", str(right),
                "--prepared-hifi-fasta", str(filtered),
                "--prepared-hifi-manifest", str(manifest),
                "--read-subtraction", "auto", "-o", str(self.root / "degap_presub_err"),
            ],
            capture_output=True,
            text=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("pre-subtracted", proc.stderr)

        # AutoGapfillerPart1 with baseline + pre-subtracted manifest (NO read_subtraction flag!) also stays off
        pre = AutoGapfillerPart1.ReadsPreprocessor(self.root / "auto_presub")
        with self._with_seqkit_path(mm_dir):
            res = pre.process(
                prepared_hifi_fasta=str(filtered),
                prepared_hifi_manifest=str(manifest),
                routing={"baseline": str(genome), "kmer_filter": False},
            )
        self.assertEqual(res["read_subtraction"], "off")
        self.assertFalse((pre.output_dir / "read-subtraction").exists())
        self.assertEqual(res["hifi_stats"]["MaxLength"], 10_000)

    def test_autogapfiller_default_auto_reuses_shared_pool_in_children_without_double_subtraction(self):
        genome = self.root / "gap_genome.fa"
        genome.write_text(">chr1\n" + "C" * 500_000 + "N" * 100 + "C" * 500_000 + "\n")
        reads = self.root / "raw_hifi.fa"
        reads.write_text(">interior_drop\n" + "C" * 10_000 + "\n>gap_keep\n" + "A" * 10_000 + "\n")
        paf = self.root / "auto.paf"
        paf.write_text(
            "interior_drop\t10000\t0\t10000\t+\tchr1\t1000100\t200000\t210000\t9990\t10000\t60\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n"
        )
        mm_dir = self._make_fake_minimap2(genome, paf)
        work = self.root / "auto_run"

        # Step 1 (default routing with baseline, no explicit read_subtraction) -> auto-enables 'auto'
        pre = AutoGapfillerPart1.ReadsPreprocessor(work)
        with self._with_seqkit_path(mm_dir):
            res = pre.process(
                hifi_reads=[str(reads)],
                routing={"baseline": str(genome.resolve()), "edge": 500, "kmer_filter": False},
            )
        self.assertEqual(res["read_subtraction"], "auto")
        filtered = Path(res["hifi_fasta"])
        self.assertEqual(filtered.name, "filtered_hifi.fa")
        self.assertNotIn(">interior_drop", filtered.read_text())
        self.assertIn(">gap_keep", filtered.read_text())

        # Step 2 + Step 3 (JobManager without explicit read_subtraction inherits 'auto' from Part1)
        AutoGapfillerPart2.GapDetector(str(genome), str(work)).detect()
        mgr = AutoGapfillerPart3.JobManager(
            work,
            degap_params={
                "hifi": [str(reads)],
                "kmer_filter": False,
                "thread": 1,
                "edge": 500,
                "MaximumExtensionLength": 5000,
                "MaximumExtensionRound": 1,
            },
        )
        self.assertEqual(mgr.degap_params["read_subtraction"], "auto")
        captured = {}
        with patch.object(DirectBridge, "batch_read_plan", side_effect=lambda *a, **kw: captured.update(kw)):
            mgr.setup_jobs()
        self.assertEqual(Path(captured["pools"][0][1]).resolve(), filtered.resolve())
        self.assertEqual(
            Path(captured["polishing_pools"][0][1]).resolve(),
            (pre.processed_dir / "hifi_reads.fa").resolve(),
        )
        job_dir = Path(mgr.job_dirs[0]["job_dir"])
        self.assertTrue((job_dir / "read-subtraction").is_symlink())
        run_sh = (job_dir / "run.sh").read_text()
        self.assertIn("--read-subtraction auto", run_sh)
        self.assertNotIn("--genome", run_sh)

        # Child DEGAP.py MUST reuse Part1's shared read-subtraction cache without calling minimap2 again!
        child_argv = [
            "--mode", "gapfiller",
            "--out", str(job_dir),
            "--seqleft", str(job_dir / "seqleft.fasta"),
            "--seqright", str(job_dir / "seqright.fasta"),
            "--hifi", str(reads),
            "--tandem-baseline", str(genome),
            "--no-kmer-filter",
            "--read-subtraction", "auto",
            "--edge", "500",
            "--MaximumExtensionRound", "0",
            "--remove", "3",
            "-t", "1",
        ]
        # Remove minimap2 from PATH by replacing it with a failing script: child must NEVER execute minimap2!
        fail_mm = self.root / "fail_mm"
        fail_mm.mkdir()
        bad_mm = fail_mm / "minimap2"
        bad_mm.write_text("#!/bin/sh\necho 'minimap2 must not run in child worker' >&2\nexit 99\n")
        bad_mm.chmod(0o755)
        ns, _ = self._run_degap_cli(child_argv, patch_runner=(GapFiller, "GapFiller"), extra_bin=fail_mm)
        self.assertEqual(Path(ns["original_reads_info"]["working_hifi"]).resolve(), filtered.resolve())
        self.assertNotIn("protected_flanks", ns["routing"])

    @unittest.skipUnless(shutil.which("minimap2"), "requires native minimap2")
    def test_non_n_locus_protection_retains_target_reads_and_subtracts_distant_interior(self):
        rng = random.Random(20261208)
        chrom = "".join(rng.choices("ACGT", k=1_000_000))
        genome = self.root / "continuous.fa"
        genome.write_text(f">chr1\n{chrom}\n")

        # Continuous chromosome with NO N-gap: user splits/trims at 500_000..505_000
        left_fa = self.root / "seqleft.fa"
        right_fa = self.root / "seqright.fa"
        left_fa.write_text(f">L\n{chrom[480_000:500_000]}\n")
        right_fa.write_text(f">R\n{chrom[505_000:525_000]}\n")

        reads_fa = self.root / "reads.fa"
        reads_fa.write_text(
            "".join([
                f">distant_left\n{chrom[200_000:210_000]}\n",
                f">near_left\n{chrom[470_000:480_000]}\n",
                f">bridging_target\n{chrom[490_000:510_000]}\n",
                f">near_right\n{chrom[520_000:530_000]}\n",
                f">distant_right\n{chrom[750_000:760_000]}\n",
            ])
        )

        # Baseline whole-genome subtraction WITHOUT target flank protection subtracts ALL 5 interior reads
        dest_plain = self.root / "plain_no_flanks"
        sub.run(reads_fa, genome, "hifi", dest_plain, mode="auto")
        plain_sub = set(gzip.open(dest_plain / "subtracted_ids.txt.gz", "rt").read().splitlines())
        self.assertEqual(
            plain_sub,
            {"distant_left", "near_left", "bridging_target", "near_right", "distant_right"},
        )

        # WITH target flank protection, target-flank reads are RETAINED while distant interior reads are SUBTRACTED!
        dest_prot = self.root / "protected_flanks"
        out_fa = Path(
            sub.run(
                reads_fa,
                genome,
                "hifi",
                dest_prot,
                mode="auto",
                protected_flanks={"left": left_fa, "right": right_fa},
            )
        )
        receipt = json.loads((dest_prot / "read-subtraction.json").read_text())
        self.assertEqual(
            receipt["options"]["extra_protected_intervals"],
            {"chr1": [[500_000, 500_000], [505_000, 505_000]]},
        )
        prot_sub = set(gzip.open(dest_prot / "subtracted_ids.txt.gz", "rt").read().splitlines())
        self.assertEqual(prot_sub, {"distant_left", "distant_right"})
        with FaiReadStore(out_fa) as store:
            self.assertEqual(list(store), ["near_left", "bridging_target", "near_right"])
        self.assertEqual(receipt["counts"]["retention_reasons"], {"target_flank": 3})

        # Cache reuse with identical flanks succeeds without invoking minimap2
        with patch("ReadSubtraction.subprocess.run", side_effect=AssertionError("must reuse cache")):
            reused = sub.run(
                reads_fa,
                genome,
                "hifi",
                dest_prot,
                mode="auto",
                protected_flanks={"left": left_fa, "right": right_fa},
            )
        self.assertEqual(Path(reused).resolve(), out_fa.resolve())

        # Different non-N target flanks MUST NOT reuse stale cache (fail closed!)
        left2 = self.root / "seqleft2.fa"
        right2 = self.root / "seqright2.fa"
        left2.write_text(f">L2\n{chrom[280_000:300_000]}\n")
        right2.write_text(f">R2\n{chrom[305_000:325_000]}\n")
        with self.assertRaisesRegex(ValueError, "Subtraction settings changed"):
            sub.run(
                reads_fa,
                genome,
                "hifi",
                dest_prot,
                mode="auto",
                protected_flanks={"left": left2, "right": right2},
            )

        # Tier 2 minimap2 fallback: slightly edited flank (not exact substring) still protects the target locus!
        edited_seq = list(chrom[480_000:500_000])
        for pos in (1000, 5000, 15000):
            edited_seq[pos] = "A" if edited_seq[pos] != "A" else "T"
        edited_left = self.root / "edited_left.fa"
        edited_left.write_text(">L_edit\n" + "".join(edited_seq) + "\n")
        dest_edited = self.root / "edited_flank_prot"
        out_edited = Path(
            sub.run(
                reads_fa,
                genome,
                "hifi",
                dest_edited,
                mode="auto",
                protected_flanks={"left": edited_left, "right": right_fa},
            )
        )
        with FaiReadStore(out_edited) as store:
            self.assertEqual(list(store), ["near_left", "bridging_target", "near_right"])

        # Full DEGAP.py --mode gapfiller -g continuous.fa end-to-end verification
        degap_out = self.root / "degap_non_n"
        ns, call = self._run_degap_cli(
            [
                "--mode", "gapfiller", "-g", str(genome),
                "--seqleft", str(left_fa), "--seqright", str(right_fa),
                "--hifi", str(reads_fa),
                "--no-kmer-filter", "--remove", "3", "-t", "1", "-o", str(degap_out),
            ],
            patch_runner=(GapFiller, "GapFiller"),
        )
        self.assertEqual(ns["routing"]["read_subtraction"], "auto")
        self.assertEqual(call.call_args.kwargs["tandem_baseline"], str(genome))
        self.assertIn("Number\t5", (degap_out / "HiFi.reads.stat").read_text())
        with FaiReadStore(ns["original_reads_info"]["working_hifi"]) as store:
            self.assertEqual(list(store), ["near_left", "bridging_target", "near_right"])

    @unittest.skipUnless(shutil.which("minimap2"), "requires native minimap2")
    def test_native_n_gap_and_contig_end_flanks_collapse_to_empty_and_reuse_whole_genome_cache(self):
        rng = random.Random(20261209)
        seg1 = "".join(rng.choices("ACGT", k=400_000))
        seg2 = "".join(rng.choices("ACGT", k=400_000))
        seg3 = "".join(rng.choices("ACGT", k=400_000))
        # Two native N-gaps on chr1: [400_000, 400_100) and [800_100, 800_200)
        genome = self.root / "gapped.fa"
        genome.write_text(f">chr1\n{seg1}{'N' * 100}{seg2}{'N' * 100}{seg3}\n")

        gap1_left = self.root / "g1_left.fa"
        gap1_right = self.root / "g1_right.fa"
        gap1_left.write_text(f">g1L\n{seg1[-20_000:]}\n")
        gap1_right.write_text(f">g1R\n{seg2[:20_000]}\n")

        # Also test reverse-complemented flanks of gap2 and contig-end flanks
        gap2_left_rc = self.root / "g2_left_rc.fa"
        gap2_right_rc = self.root / "g2_right_rc.fa"
        gap2_left_rc.write_text(">g2L_rc\n" + sub._rc_bytes(seg3[:20_000].encode()).decode() + "\n")
        gap2_right_rc.write_text(">g2R_rc\n" + sub._rc_bytes(seg2[-20_000:].encode()).decode() + "\n")

        end_left = self.root / "end_left.fa"
        end_right = self.root / "end_right.fa"
        end_left.write_text(f">endL\n{seg3[-20_000:]}\n")
        end_right.write_text(f">endR\n{seg1[:20_000]}\n")

        # Canonical extra protected intervals MUST collapse to empty for ALL native N-gap / contig-end flanks!
        self.assertEqual(sub.locate_protected_flanks(genome, {"left": gap1_left, "right": gap1_right}), {})
        self.assertEqual(sub.locate_protected_flanks(genome, {"left": gap2_left_rc, "right": gap2_right_rc}), {})
        self.assertEqual(sub.locate_protected_flanks(genome, {"left": end_left, "right": end_right}), {})

        reads_fa = self.root / "gapped_reads.fa"
        reads_fa.write_text(
            "".join([
                f">interior_seg1\n{seg1[200_000:210_000]}\n",
                f">near_gap1\n{seg1[380_000:390_000]}\n",
                f">interior_seg2\n{seg2[199_900:209_900]}\n",
            ])
        )

        # Standard whole-genome subtraction
        dest_whole = self.root / "whole_cache"
        out_whole = Path(sub.run(reads_fa, genome, "hifi", dest_whole, mode="auto"))
        rec_whole = json.loads((dest_whole / "read-subtraction.json").read_text())
        self.assertNotIn("extra_protected_intervals", rec_whole["options"])
        self.assertEqual(rec_whole["counts"]["subtracted"], 2)
        self.assertEqual(rec_whole["counts"]["retention_reasons"], {"gap": 1})

        # Gap1 subtraction produces identical options, counts, and SHA-256
        dest_gap1 = self.root / "gap1_cache"
        out_gap1 = Path(
            sub.run(
                reads_fa,
                genome,
                "hifi",
                dest_gap1,
                mode="auto",
                protected_flanks={"left": gap1_left, "right": gap1_right},
            )
        )
        rec_gap1 = json.loads((dest_gap1 / "read-subtraction.json").read_text())
        self.assertNotIn("extra_protected_intervals", rec_gap1["options"])
        self.assertEqual(rec_gap1["options"], rec_whole["options"])
        self.assertEqual(rec_gap1["counts"], rec_whole["counts"])
        self.assertEqual(rec_gap1["output_fasta"]["sha256"], rec_whole["output_fasta"]["sha256"])

        # Reusing dest_whole directly for gap1 AND gap2 succeeds without invoking minimap2!
        with patch("ReadSubtraction.subprocess.run", side_effect=AssertionError("must reuse whole-genome cache")):
            r1 = sub.run(
                reads_fa, genome, "hifi", dest_whole, mode="auto",
                protected_flanks={"left": gap1_left, "right": gap1_right},
            )
            r2 = sub.run(
                reads_fa, genome, "hifi", dest_whole, mode="auto",
                protected_flanks={"left": gap2_left_rc, "right": gap2_right_rc},
            )
        self.assertEqual(Path(r1).resolve(), out_whole.resolve())
        self.assertEqual(Path(r2).resolve(), out_whole.resolve())

    def test_exact_paralog_flanks_protect_all_matching_loci(self):
        rng = random.Random(20261210)
        flank_seq = "".join(rng.choices("ACGT", k=5_000))
        chrom1 = "".join(rng.choices("ACGT", k=300_000)) + flank_seq + "".join(rng.choices("ACGT", k=300_000))
        chrom2 = "".join(rng.choices("ACGT", k=400_000)) + flank_seq + "".join(rng.choices("ACGT", k=300_000))
        genome = self.root / "paralog.fa"
        genome.write_text(f">chr1\n{chrom1}\n>chr2\n{chrom2}\n")
        left_fa = self.root / "paralog_left.fa"
        left_fa.write_text(f">pL\n{flank_seq}\n")
        extra = sub.locate_protected_flanks(genome, {"left": left_fa})
        self.assertEqual(extra, {"chr1": [[305_000, 305_000]], "chr2": [[405_000, 405_000]]})

    def test_prepared_normalized_non_subtracted_reads_auto_subtract_and_drop_parent_parts(self):
        genome = self.root / "genome.fa"
        genome.write_text(">chr1\n" + "C" * 800_000 + "\n")
        left = self.root / "left.fa"
        right = self.root / "right.fa"
        left.write_text(">L\n" + "A" * 500 + "\n")
        right.write_text(">R\n" + "T" * 500 + "\n")
        parent = self.root / "norm_hifi.fa"
        parent.write_text(">inside\n" + "C" * 10_000 + "\n>keep\n" + "G" * 500 + "\n")
        parts = self.root / "parent_parts"
        parts.mkdir()
        (parts / "part001.fa").write_bytes(parent.read_bytes())
        paf = self.root / "norm.paf"
        paf.write_text(
            "inside\t10000\t0\t10000\t+\tchr1\t800000\t400000\t410000\t9990\t10000\t60\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n"
        )
        mm_dir = self._make_fake_minimap2(genome, paf)
        out = self.root / "norm_auto"
        ns, _ = self._run_degap_cli(
            [
                "--mode", "gapfiller", "-g", str(genome),
                "--seqleft", str(left), "--seqright", str(right),
                "--prepared-hifi-fasta", str(parent),
                "--prepared-hifi-parts", str(parts),
                "--remove", "3", "-t", "1", "-o", str(out),
            ],
            patch_runner=(GapFiller, "GapFiller"),
            extra_bin=mm_dir,
        )
        self.assertEqual(ns["routing"]["read_subtraction"], "auto")
        # Parent shards must NOT be symlinked as hifi_reads_part; residual pool must be freshly split & bound.
        self.assertFalse((out / "hifi_reads_part").is_symlink())
        sub.verify_parts(ns["original_reads_info"]["working_hifi"], out / "hifi_reads_part")
        shard = next((out / "hifi_reads_part").glob("*.fa*"))
        self.assertNotIn(">inside", shard.read_text())
        self.assertIn(">keep", shard.read_text())

    def test_autogapfiller_pipeline_controller_propagates_resolved_auto_and_off(self):
        from types import SimpleNamespace

        genome = self.root / "ag_genome.fa"
        genome.write_text(">chr1\n" + "C" * 500_000 + "N" * 100 + "C" * 500_000 + "\n")
        reads = self.root / "ag_hifi.fa"
        reads.write_text(">drop\n" + "C" * 10_000 + "\n>keep\n" + "A" * 10_000 + "\n")
        paf = self.root / "ag.paf"
        paf.write_text(
            "drop\t10000\t0\t10000\t+\tchr1\t1000100\t200000\t210000\t9990\t10000\t60\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n"
        )
        mm_dir = self._make_fake_minimap2(genome, paf)

        def make_args(out_dir, **overrides):
            base = dict(
                genome=str(genome),
                output=str(out_dir),
                hifi=[str(reads)],
                ont=None,
                work=1,
                thread=1,
                setup_only=True,
                kmer_size=41,
                kmer_num=20,
                kmer_filter=False,
                MaximumExtensionLength=500000,
                MaximumExtensionRound=10,
                filterDepthHifi=None,
                filterDepthOnt=None,
                edge=500,
                remove=3,
                prepared_hifi_fasta=None,
                prepared_hifi_parts=None,
                prepared_hifi_manifest=None,
                prepared_ont_fasta=None,
                prepared_ont_parts=None,
                prepared_ont_manifest=None,
            )
            base.update(overrides)
            return SimpleNamespace(**base)

        # Default (no explicit read_subtraction) -> Step 1 resolves 'auto' and propagates into degap_params
        out_auto = self.root / "ag_auto"
        with self._with_seqkit_path(mm_dir):
            pipe = AutoGapfiller.AutoGapfiller(make_args(out_auto))
            pipe._run_step1()
            params = pipe._build_degap_params()
        self.assertEqual(pipe.effective_read_subtraction, "auto")
        self.assertEqual(params["read_subtraction"], "auto")
        self.assertTrue((out_auto / "01.reads_preprocessor/read-subtraction/hifi/read-subtraction.json").is_file())

        # Explicit read_subtraction='off' -> Step 1 stays 'off' and propagates 'off'
        out_off = self.root / "ag_off"
        with self._with_seqkit_path(mm_dir):
            pipe_off = AutoGapfiller.AutoGapfiller(make_args(out_off, read_subtraction="off"))
            pipe_off._run_step1()
            params_off = pipe_off._build_degap_params()
        self.assertEqual(pipe_off.effective_read_subtraction, "off")
        self.assertEqual(params_off["read_subtraction"], "off")
        self.assertFalse((out_off / "01.reads_preprocessor/read-subtraction").exists())


if __name__ == "__main__":
    unittest.main()
