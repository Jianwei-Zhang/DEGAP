from dataclasses import replace
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from ExtensionFamilies import AttemptResult, FamilySearch, Version
from FamilyOverlap import MummerOverlap, joined_sequence, parse_coords
import FamilyOverlap

TOOLS_AVAILABLE = all(shutil.which(name) for name in ("nucmer", "delta-filter", "show-coords"))


class CoordsTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.left = Version("L", 1, "unused-left", "fixture", 50000)
        self.right = Version("R", 1, "unused-right", "fixture", 40000)
        self.path = self.root / "coords"

    def row(self, *, a=1, b=12000, c=8501, d=20500, identity=99.9, names=("right", "left")):
        return "\t".join(map(str, (a, b, c, d, abs(b-a)+1, abs(d-c)+1,
                                   identity, 20500, 20500, 0, 0, *names))) + "\n"

    def parse(self, text, **kwargs):
        self.path.write_text(text)
        return parse_coords(self.path, kwargs.pop("left", self.left), kwargs.pop("right", self.right),
                            left_offset=29500, left_tail_length=20500, right_tail_length=20500,
                            edge=500, **kwargs)

    def test_coordinates_restore_full_sequence_offsets(self):
        hit, = self.parse(self.row())
        self.assertEqual((hit.left_start, hit.left_end, hit.right_start, hit.right_end),
                         (38000, 50000, 0, 12000))
        self.assertEqual((hit.overlap, hit.overhang), (12000, 0))

    def test_reverse_and_nonterminal_alignments_are_not_connections(self):
        self.assertEqual(self.parse(self.row(c=20500, d=8501)), [])
        self.assertEqual(self.parse(self.row(a=1001, b=13000)), [])
        self.assertEqual(self.parse(self.row(c=7500, d=19499)), [])

    def test_short_overlap_is_not_accepted(self):
        self.assertEqual(self.parse(self.row(b=9999, c=10502)), [])

    def test_initial_identity_gate_does_not_silently_change_extension_gate(self):
        text = self.row(identity=79.9)
        self.assertEqual(self.parse(text, left=replace(self.left, number=0),
                                    right=replace(self.right, number=0)), [])
        self.assertEqual(len(self.parse(text)), 1)

    def test_malformed_coords_are_errors_not_no_overlap(self):
        for text in ("broken\n", self.row(names=("wrong", "left")), self.row(identity=float("nan")),
                     self.row(b=30000)):
            with self.subTest(text=text), self.assertRaisesRegex(ValueError, "coordinates"):
                self.parse(text)

    def test_empty_coords_mean_valid_no_overlap(self):
        self.assertEqual(self.parse(""), [])

    def test_join_uses_coordinates_not_overlap_length(self):
        a, b = self.root / "left.fa", self.root / "right.fa"
        a.write_text(">left\nAAAACCCCGG\n")
        b.write_text(">right\nTCCCCGGGG\n")
        left, right = Version.capture("L", 1, a), Version.capture("R", 2, b)
        from ExtensionFamilies import Connection
        hit = Connection("L", 1, "R", 2, 99, 4, 3, 4, 8, 1, 5)
        self.assertEqual(joined_sequence(hit, left, right), "AAAACCCCGGGG")

    def test_parse_coords_records_chain_and_background_blocks_without_mutating_stats(self):
        text = (
            self.row(a=1, b=6000, c=8401, d=14400, identity=99.6)
            + self.row(a=6101, b=12100, c=14501, d=20500, identity=99.4)
            + self.row(a=15001, b=16500, c=2500, d=1001, identity=96.0)
        )
        stats = {}
        raw_blocks = []
        hits = self.parse(text, diagnostics=stats, block_sink=raw_blocks)
        self.assertEqual(stats, {"blocks": 3, "short": 2, "nonterminal": 0, "inverted": 1})
        self.assertEqual(len(raw_blocks), 3)
        self.assertEqual([b["strand"] for b in raw_blocks], ["+", "+", "-"])
        self.assertEqual(len(hits), 1)
        ev = hits[0].evidence
        self.assertEqual(ev["alignment_type"], "collinear_chain")
        self.assertEqual(len(ev["chain_blocks"]), 2)
        self.assertEqual(ev["chain_blocks"][0]["left_start"], 37900)
        self.assertEqual(ev["chain_blocks"][1]["right_end"], 12100)

    def test_stage_cache_rejects_same_width_input_and_output_rewrites(self):
        """Finding #7: MummerOverlap._stage rejects same-width input/output edits."""
        tools_dir = self.root / "tools"; tools_dir.mkdir()
        cmds = {}
        for name in ("nucmer", "delta-filter", "show-coords"):
            exe = tools_dir / name
            exe.write_text("#!/bin/sh\ncat \"$@\"\n"); exe.chmod(0o755)
            cmds[name] = str(exe)
        ov = MummerOverlap(self.root / "ov", 10, tools=cmds)
        stage_dir = self.root / "stage"; stage_dir.mkdir()
        inp = stage_dir / "in.txt"; inp.write_text("AAAA")
        out = stage_dir / "out.txt"
        cmd = ["cat", str(inp)]
        ov._stage(stage_dir, "cat", cmd, [inp], out)
        self.assertEqual(out.read_text(), "AAAA")
        # Same-width input edit must NOT silently hit cache
        inp.write_text("CCCC")
        with self.assertRaisesRegex(ValueError, "Invalid completed overlap stage"):
            ov._stage(stage_dir, "cat", cmd, [inp], out)
        # Restore input, then same-width output edit must NOT hit cache
        inp.write_text("AAAA")
        out.write_text("GGGG")
        with self.assertRaisesRegex(ValueError, "Invalid completed overlap stage"):
            ov._stage(stage_dir, "cat", cmd, [inp], out)

    def test_content_hash_cross_file_equality_above_1mib(self):
        """Finding #7: Copied/regenerated >1 MiB files with identical content compare equal."""
        import os
        from FamilyTools import content_hash
        payload = b"ACGT" * 270000  # > 1 MiB
        a = self.root / "a.delta"; b = self.root / "b.delta"
        a.write_bytes(payload)
        b.write_bytes(payload)
        os.utime(b, (a.stat().st_atime, a.stat().st_mtime + 10))
        self.assertEqual(content_hash(a), content_hash(b))


@unittest.skipUnless(TOOLS_AVAILABLE, "MUMmer tools are required for the real alignment fixtures")
class RealMummerTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        rng = random.Random(913)
        self.truth = "".join(rng.choices("ACGT", k=52000))
        self.left = self.write("L", self.truth[:6000])
        self.right = self.write("R", self.truth[-6000:])
        self.overlap = MummerOverlap(self.root / "overlaps", 500)

    def write(self, name, sequence):
        path = self.root / (name + ".fa")
        path.write_text(f">{name}\n{sequence}\n")
        return str(path)

    def test_real_both_sides_overlap_reconstructs_known_sequence(self):
        calls = []
        def extend(family, directory):
            calls.append(family.key)
            sequence = self.truth[:31000] if family.key == "L" else self.truth[-31000:]
            path = directory / "extension.fa"
            path.write_text(">extension\n" + sequence + "\n")
            return AttemptResult(str(path), ("fixture-read",))
        search = FamilySearch(self.root / "search", [("L", "rightward", self.left),
                                                     ("R", "leftward", self.right)],
                              primary="L", context=self.overlap.contract)
        search.run(extend, self.overlap)
        self.assertEqual(calls, ["L", "R"])
        self.assertEqual((search.status, search.total_length), ("closed", 50000))
        self.assertEqual(joined_sequence(search.winner, search.families["L"].current,
                                        search.families["R"].current), self.truth)

    def test_real_l3_r2_closure_despite_bad_r3(self):
        def extend(family, directory):
            length = 6000 + family.attempts * 10000
            sequence = self.truth[:length] if family.key == "L" else self.truth[-length:]
            if family.key == "R" and family.attempts == 3:
                sequence = "A" * 10000 + self.truth[-26000:]
            path = directory / "extension.fa"
            path.write_text(">extension\n" + sequence + "\n")
            return AttemptResult(str(path))
        search = FamilySearch(self.root / "search", [("L", "rightward", self.left),
                                                     ("R", "leftward", self.right)],
                              primary="R", context=self.overlap.contract, max_rounds=6)
        search.run(extend, self.overlap)
        self.assertEqual((search.status, search.winner.left_version, search.winner.right_version),
                         ("closed", 3, 2))
        self.assertEqual(search.families["R"].current.number, 3)
        self.assertEqual(joined_sequence(search.winner, search.families["L"].versions[3],
                                        search.families["R"].versions[2]), self.truth)

    def test_completed_stages_reused_after_show_coords_failure(self):
        left = Version.capture("L", 1, self.write("extendedL", self.truth[:31000]))
        right = Version.capture("R", 1, self.write("extendedR", self.truth[-31000:]))
        real_run = subprocess.run
        calls = []
        failed = False
        def run(command, **kwargs):
            nonlocal failed
            name = Path(command[0]).name
            calls.append(name)
            if name == "show-coords" and not failed:
                failed = True
                raise subprocess.CalledProcessError(1, command)
            return real_run(command, **kwargs)
        with patch.object(FamilyOverlap.subprocess, "run", side_effect=run):
            with self.assertRaises(subprocess.CalledProcessError):
                self.overlap(left, right)
            matches = self.overlap(left, right)
        self.assertTrue(matches)
        self.assertEqual(calls.count("nucmer"), 1)
        self.assertEqual(calls.count("delta-filter"), 1)
        self.assertEqual(calls.count("show-coords"), 2)
        with patch.object(FamilyOverlap.subprocess, "run", side_effect=AssertionError("unexpected rerun")):
            self.assertEqual(self.overlap(left, right), matches)

    def test_alignment_reused_when_identical_sequences_change_family_labels(self):
        left = Version.capture("primary", 1, self.write("extendedL", self.truth[:31000]))
        right = Version.capture("candidate0", 1, self.write("extendedR", self.truth[-31000:]))
        first = self.overlap(left, right)
        with patch.object(FamilyOverlap.subprocess, "run", side_effect=AssertionError("unnecessary remapping")):
            second = self.overlap(replace(left, family="candidate2"), replace(right, family="primary"))
        self.assertEqual(len(first), len(second))
        self.assertEqual(second[0].left_family, "candidate2")
        self.assertEqual(second[0].right_family, "primary")
        self.assertEqual(second[0].identity, first[0].identity)

    def test_corrupt_completed_stage_is_not_silently_reused_or_overwritten(self):
        left = Version.capture("L", 1, self.write("extendedL", self.truth[:31000]))
        right = Version.capture("R", 1, self.write("extendedR", self.truth[-31000:]))
        self.overlap(left, right)
        coords, = (self.root / "overlaps").glob("*/alignment.coords")
        coords.write_text("corrupted")
        with self.assertRaisesRegex(ValueError, "completed overlap stage"):
            self.overlap(left, right)
        self.assertEqual(coords.read_text(), "corrupted")

    def test_rejected_short_overlap_records_real_alignment_blocks_in_diagnostic(self):
        # Construct L and R sharing a 300 bp terminal overlap (below min_overlap=500)
        rng = random.Random(2026)
        left_seq = "".join(rng.choices("ACGT", k=3000))
        right_seq = left_seq[-300:] + "".join(rng.choices("ACGT", k=3000))
        left = Version.capture("L", 1, self.write("shortL", left_seq))
        right = Version.capture("R", 1, self.write("shortR", right_seq))
        matches = self.overlap(left, right)
        self.assertEqual(matches, [])
        diag = self.overlap.diagnostic(left, right)
        self.assertEqual(diag["status"], "rejected")
        self.assertEqual(diag["reason"], "overlap_below_minimum")
        self.assertTrue(diag.get("alignment_blocks"))
        blk = diag["alignment_blocks"][0]
        self.assertEqual(blk["strand"], "+")
        self.assertGreaterEqual(blk["left_end"] - blk["left_start"], 280)
        self.assertLessEqual(blk["right_start"], 20)

    def test_medium_overlap_requires_read_backed_boundary_verification(self):
        from types import SimpleNamespace

        if not shutil.which("minimap2"):
            self.skipTest("minimap2 required")
        rng = random.Random(202612)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        u_left = dna(6000)
        shared = dna(3400)
        u_right = dna(6000)
        left_seq = u_left + shared
        right_seq = shared + u_right
        left = Version.capture("L", 1, self.write("medL", left_seq))
        right = Version.capture("R", 1, self.write("medR", right_seq))
        # 1) Without validator sources, medium overlap (<10 kb) remains rejected.
        ov_no_reads = FamilyOverlap.MummerOverlap(self.root / "ov_noreads", 500)
        self.assertEqual(ov_no_reads(left, right), [])
        # 2) With validator sources lacking spanning reads across the seam, still rejected.
        non_span = self.write("non_span_reads", u_left[:3000])
        ov_unbacked = FamilyOverlap.MummerOverlap(self.root / "ov_unbacked", 500)
        base_unbacked = SimpleNamespace(
            data_type="hifi",
            reads_info={"working_hifi": str(non_span)},
            thread=1,
        )
        ov_unbacked.configure_boundaries(
            base_unbacked, [("L", "rightward", str(left.path)), ("R", "leftward", str(right.path))]
        )
        self.assertEqual(ov_unbacked(left, right), [])
        self.assertEqual(
            ov_unbacked.diagnostic(left, right)["stages"][-1]["reason"],
            "insufficient_spanning_reads_for_medium_overlap",
        )
        # 3) With >=2 primary spanning reads crossing +-500 bp around the seam, accepted!
        full_truth = u_left + shared + u_right
        seam = len(u_left)
        reads_path = self.root / "span_reads.fa"
        reads_path.write_text(
            f">r1\n{full_truth[seam - 1800 : seam + 4800]}\n"
            f">r2\n{full_truth[seam - 1500 : seam + 5000]}\n"
        )
        ov_backed = FamilyOverlap.MummerOverlap(self.root / "ov_backed", 500)
        base_backed = SimpleNamespace(
            data_type="hifi",
            reads_info={"working_hifi": str(reads_path)},
            thread=1,
        )
        ov_backed.configure_boundaries(
            base_backed, [("L", "rightward", str(left.path)), ("R", "leftward", str(right.path))]
        )
        matches = ov_backed(left, right)
        self.assertEqual(len(matches), 1)
        self.assertEqual(joined_sequence(matches[0], left, right), full_truth)


if __name__ == "__main__":
    unittest.main()


class TandemDovetailTests(unittest.TestCase):
    def test_both_directions_and_no_locus_or_short_block(self):
        from FamilyOverlap import tandem_dovetail
        from TandemTail import rc
        import random

        r = random.Random(70)
        core = "C" + "".join(r.choices("ACGT", k=11998)) + "C"
        rep = "TA" * 800
        a = "A" * 1500 + core + rep
        b = "G" * 100 + core + "TA" * 1200 + "C" * 700
        # The right input begins in its retained (ordinary-edge) context.
        block = dict(
            left_start=1500, left_end=13500, right_start=100, right_end=12100, strand="+", identity=99.0
        )
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "base"
            p.write_text(">ref\n" + b + "\n")
            v = tandem_dovetail(a, b, block, 500, p)
            self.assertEqual(v["tandem_cuts"], [13500, 12100])
            self.assertTrue(v["requires_seam_read_support"])
            self.assertIsNone(tandem_dovetail(a, b, dict(block, identity=96.9), 500, p))
            self.assertIsNone(tandem_dovetail(a, b, dict(block, right_end=10099), 500, p))
            self.assertIsNone(tandem_dovetail(a, b, block, 500, None))
            rev = dict(
                block,
                left_start=len(b) - 12100,
                left_end=len(b) - 100,
                right_start=len(a) - 13500,
                right_end=len(a) - 1500,
            )
            self.assertEqual(tandem_dovetail(rc(b),rc(a),rev,500,p)['tandem_cuts'],[len(b)-12100,len(a)-13500]);p.write_text('>x\n'+b+'\n>y\n'+rc(core)+'\n');self.assertIsNone(tandem_dovetail(a,b,block,500,p))
