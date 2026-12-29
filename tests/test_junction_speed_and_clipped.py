"""Small deterministic fixtures for the bounded junction support path."""
import io
from pathlib import Path
import random
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from ExtensionFamilies import Connection, Version
import JunctionRepair as jr


def paf(name, size, ts, span, *, qs=0, qlen=None, qspan=None, matches=None, mapq=60, strand="+", tp="P", cs=None):
    fields = [name, qlen or qspan or span, qs, qs + (qspan or span), strand, "draft", size, ts, ts + span,
              span if matches is None else matches, span, mapq, "tp:A:" + tp]
    if cs is not None:
        fields.append("cs:Z:" + cs)
    return "\t".join(map(str, fields)) + "\n"


class ScreeningTests(unittest.TestCase):
    def test_repeat_storm_top_k_is_distinct_and_order_independent(self):
        limit = jr.BoundaryVerifier.MAX_SCREEN_CANDIDATES
        strong = [paf(f"u{i}", 14000, 2000, 1000, matches=450, mapq=20) for i in range(501)]
        expected = {f"u{i}" for i in range(501)} | {f"r{i:06}" for i in range(limit - 501)}
        for reverse in (False, True):
            def rows():
                if reverse:
                    yield from strong
                for i in (reversed(range(100000)) if reverse else range(100000)):
                    yield paf(f"r{i:06}", 14000, 0, 14000, mapq=0)
                if not reverse:
                    yield from strong
                yield from strong  # Split primary rows must not consume extra slots.
            actual = jr._screen_candidates(rows(), (22000, 32000), 20000, 650, 20, limit)
            self.assertEqual(actual, expected)

    def test_span_fraction_padding_and_better_late_hit(self):
        rows = [paf("pad", 14000, 0, 2000), paf("late", 14000, 3000, 700, mapq=0),
                paf("short", 14000, 3000, 649), paf("long", 14000, 3000, 2500, matches=700),
                paf("weak", 14000, 3000, 2000, matches=899), paf("late", 14000, 3000, 2000, matches=900)]
        for order in (rows, reversed(rows)):
            self.assertEqual(jr._screen_candidates(order, (12000, 22000), 10000, 650, 20, 2, 2000),
                             {"late", "long"})

    def test_exact_subset_and_single_decode_including_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref, reads = root / "ref.fa", root / "reads.fa"
            ref.write_text(">draft\n" + "A" * 8000 + "\n")
            reads.write_text("".join(f">{name}\n" + "A" * 2000 + "\n" for name in "abcdef"))
            verifier = jr.BoundaryVerifier(SimpleNamespace(), [], root)
            verifier.tool = "fake"
            verifier.WINDOW_SCREEN_THRESHOLD_BYTES = 0
            verifier.MAX_SCREEN_CANDIDATES = 4
            screen = "".join(paf(name, 6000, 2000, 2000, mapq=0) for name in "abcde")
            screen += paf("f", 6000, 2000, 1000, matches=450, mapq=20)
            output = (paf("a", 8000, 3000, 2000, mapq=0, cs=":2000") +
                      paf("b", 8000, 3000, 2000, matches=1799, cs=":2000") +
                      paf("c", 8000, 3000, 2000, tp="S", cs=":2000") +
                      paf("f", 8000, 3000, 2000, cs=":2000"))

            def exact(cmd, stdout, **kwargs):
                self.assertEqual(Path(cmd[-2]), ref)
                self.assertEqual(Path(cmd[-1]).read_text().splitlines()[::2], [">a", ">b", ">c", ">f"])
                stdout.write(output.encode())

            with patch.object(jr.subprocess, "Popen") as screen_proc, \
                 patch.object(jr.subprocess, "run", side_effect=exact) as run, \
                 patch.object(jr, "operations", wraps=jr.operations) as decode:
                proc = screen_proc.return_value.__enter__.return_value
                proc.stdout = io.StringIO(screen)
                proc.wait.return_value = 0
                for turn, folder in enumerate(("first", "first", "shared"), 1):
                    out = root / folder
                    out.mkdir(exist_ok=True)
                    records = []
                    verifier._align_window(out, "support-ont", ref, reads, "map-ont", (3000, 5000), records=records)
                    self.assertEqual(decode.call_count, turn)
                    self.assertEqual([r["name"] for _, r in records if r["ops"]], ["f"])
                    self.assertEqual(jr.exact_seam_witnesses("A" * 8000, records, 4000, excluded=set()), {"f"})
                run.assert_called_once()
                screen_proc.assert_called_once()

    def test_filtered_primary_still_vetoes_seam_and_malformed_evidence_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "support.paf"
            path.write_text(paf("r", 2000, 0, 2000, cs=":2000") + paf("r", 2000, 0, 2000, mapq=0, cs=":2000"))
            rows = list(jr.paf_records(path, min_mapq=20, keep_filtered_primary=True))
            self.assertIsNone(rows[1]["ops"])
            self.assertEqual(jr.exact_seam_witnesses("A" * 2000, [("ont", r) for r in rows], 1000, excluded=set()), set())
            self.assertEqual(len(list(jr.paf_records(path, min_mapq=20))), 1)
            for bad in (paf("r", 2000, 0, 2000, mapq=0), paf("r", 2000, 0, 2000, cs=":1999"),
                        paf("r", 2000, 1, 2000, mapq=0, cs=":2000")):
                path.write_text(bad)
                with self.assertRaises(ValueError):
                    list(jr.paf_records(path, min_mapq=20))

    def test_many_proposals_count_the_same_touching_conflicts_as_single_votes(self):
        ref = "A" * 8000
        edits = [dict(start0=i, end0=i+1, original="A", proposed="C") for i in range(3980, 4000)]
        records = [("ont", dict(name=str(i), primary=True, mapq=60, identity=.99, strand="+-"[i%2],
                                ts=0, te=8000, ops=list(jr.operations(":3983*ac:5+G:3*at:4007"))))
                   for i in range(5)]

        def vote(items):
            return jr.read_support(ref, items, records, side="L", left_length=4000, gap_length=1000)

        self.assertEqual(vote(edits), [vote([e])[0] for e in edits])

    def test_extract_fasta_subset_preserves_order_uses_fai_and_rejects_duplicates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src = root / "reads.fa"
            dst = root / "sub.fa"
            src.write_text(">r1\nACGT\n>r2\nTGCA\n>r3\nGGCC\n")
            # Build a valid .fai index alongside src.
            fai = root / "reads.fa.fai"
            fai.write_text("r1\t4\t4\t4\t5\nr2\t4\t13\t4\t5\nr3\t4\t22\t4\t5\n")
            n = jr._extract_fasta_subset(src, dst, {"r3", "r1"})
            self.assertEqual(n, 2)
            self.assertEqual(dst.read_text(), ">r1\nACGT\n>r3\nGGCC\n")
            # Duplicate requested ID must raise even when another requested ID is absent.
            dup = root / "dup.fa"
            dup.write_text(">r1\nACGT\n>r1\nTGCA\n")
            with self.assertRaises(ValueError):
                jr._extract_fasta_subset(dup, dst, {"r1", "missing"})


class ClippedTests(unittest.TestCase):
    def setUp(self):
        rng = random.Random(8451)
        self.dna = lambda n: "".join(rng.choices("ACGT", k=n))

    def verify(self, left, right, draft, boundaries, support="", *, islands=False, seam=False, excluded=()):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)

        def write(name, text):
            path = root / (name + ".fa")
            path.write_text(f">{name}\n{text}\n")
            return path

        seeds = [("L", "rightward", write("L", left)), ("R", "leftward", write("R", right))]
        base = SimpleNamespace(internal_islands=islands, reads_info={"working_ont": str(write("reads", "A"))})
        verifier = jr.BoundaryVerifier(base, seeds, root / "junctions")
        verifier.tool = "fake"
        verifier.assembly_reads = frozenset(excluded)
        lv = Version.capture("L", 1, write("Lv", draft[:-2000]))
        rv = Version.capture("R", 1, write("Rv", draft[-5000:]))
        cand = Connection("L", 1, "R", 1, 100., 3000, 0, lv.length-3000, lv.length, 0, 3000,
                          {"requires_seam_read_support": seam})

        def run(cmd, stdout, **kwargs):
            stdout.write((boundaries if Path(cmd[-1]).name == "originals.fa" else support).encode())

        with patch.object(jr.subprocess, "run", side_effect=run):
            hit, reason = verifier(cand, lv, rv, root)
        return (jr.load_plan(hit.evidence) if hit else None), reason

    def test_clipped_overlap_retains_original_copy_only_with_proof(self):
        common = self.dna(3000)
        left = self.dna(3000) + common
        right = self.dna(20) + common[20:] + self.dna(3000)
        draft = left + right[3000:]
        for lclip, rclip in ((0, 20), (2, 20), (2, 0)):
            boundaries = (paf("L", 9000, 0, 6000-lclip, qlen=6000, cs=f":{6000-lclip}") +
                          paf("R", 9000, 3000+rclip, 6000-rclip, qs=rclip, qlen=6000, cs=f":{6000-rclip}"))
            plan, reason = self.verify(left, right, draft, boundaries)
            self.assertEqual(reason, "eligible_connection")
            self.assertEqual(jr.plan_sequence(plan), draft)
            self.assertEqual([p["kind"] for p in plan["pieces"]], ["original", "original"])
            summary = plan["summary"]
            self.assertEqual((summary["mode"], summary["gap_length"], summary["right_replace_bases"]),
                             ("overlap", -3000, 3000))
            self.assertEqual(summary["repairs"], [])
        self.assertEqual(self.verify(left, self.dna(6000), draft, boundaries)[1], "unproven_original_overlap")
        self.assertEqual(self.verify(left, right, draft, boundaries, islands=True)[1], "overlap_cannot_preserve_internal_island")
        self.assertEqual(self.verify(left, right, draft, boundaries, seam=True)[1], "insufficient_spanning_reads_for_medium_overlap")

    def test_extrapolation_only_does_not_establish_overlap(self):
        left, right = self.dna(5000) + "T" * 20, "T" * 20 + self.dna(5000)
        boundaries = (paf("L", 10020, 0, 5000, qlen=5020, cs=":5000") +
                      paf("R", 10020, 5020, 5000, qs=20, qlen=5020, cs=":5000"))
        self.assertEqual(self.verify(left, right, left + right[20:], boundaries)[1],
                         "unresolved_clipped_original_boundaries")

    def test_internal_tip_indel_is_an_edit_not_gap_sequence(self):
        for side in ("L", "R"):
            for delta in (-1, 1):
                old = self.dna(40)
                new = old[:20] + ("A" if delta == 1 else "") + old[20 if delta == 1 else 21:]
                core_l, core_r, gap = self.dna(4000), self.dna(4000), self.dna(900)
                left = core_l + (old if side == "L" else "")
                right = (old if side == "R" else "") + core_r
                draft = core_l + (new + gap if side == "L" else gap + new) + core_r
                boundaries = (paf("L", len(draft), 0, 4000, qlen=len(left), cs=":4000") +
                              paf("R", len(draft), len(draft)-4000, 4000, qs=len(right)-4000, qlen=len(right), cs=":4000"))
                start = 4000 if side == "L" else 4900
                cs = f":{start}-{old}+{new}:{8900-start}"
                support = "".join(paf(str(i), 8940, 0, 8940, qspan=len(draft), matches=8900,
                                      strand="+-"[i%2], cs=cs) for i in range(5))
                plan, reason = self.verify(left, right, draft, boundaries, support)
                self.assertEqual(reason, "eligible_connection", (side, delta))
                self.assertEqual(jr.plan_sequence(plan), draft)
                summary = plan["summary"]
                self.assertEqual(summary["policy"]["version"], "bounded-read-backed-v4")
                self.assertEqual((summary["gap_length"], summary["flank_length_delta"]), (900, delta))
                [edit] = [r for r in summary["repairs"] if r["status"] == "accepted"]
                self.assertEqual((edit["original"], edit["proposed"], edit["alt_reads"]), (old, new, 5))
                self.assertEqual(self.verify(left, right, draft, boundaries, support, excluded={"0"})[1],
                                 f"insufficient_read_support_for_clipped_original_{side}_boundary")

    def test_ont_context_noise_does_not_relax_allele_or_fraction(self):
        ref = self.dna(9000)
        old, new = ref[3990:4000], self.dna(10)
        edit = dict(start0=3990, end0=4000, original=old, proposed=new, candidate_source="terminal_projection")
        noise = "".join("*" + ref[i] + ("A" if ref[i] != "A" else "T") for i in range(3960, 3965))

        def vote(platform, others):
            rows = []
            for i in range(5 + others):
                allele = new if i < 5 else self.dna(10)
                ops = jr.operations(f":3960{noise}:25-{old}+{allele}:5000")
                rows.append((platform, dict(name=str(i), primary=True, mapq=60, identity=.98,
                                            strand="+-"[i%2], ts=0, te=9000, ops=list(ops))))
            return jr.read_support(ref, [edit], rows, side="L", left_length=4000, gap_length=1000)[0]

        self.assertEqual(vote("ont", 1)["status"], "accepted")
        self.assertEqual(vote("ont", 2)["status"], "retained")
        self.assertEqual(vote("hifi", 0)["unresolved_context_reads"], 5)
