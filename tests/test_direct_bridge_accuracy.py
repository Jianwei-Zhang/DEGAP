import gzip
import json
import random
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import DirectBridge as db


class ProjectionTests(unittest.TestCase):
    def project(self, cigar, *, mq=60, platform="ont", clip="", tail="", side="L", rescue=False, str_wing=False):
        ops = [(int(n), op) for n, op in db._CIGAR_RE.findall(cigar)]
        t = sum(n for n, op in ops if op != "I")
        q = sum(n for n, op in ops if op != "D")
        core = "A" * t if str_wing else "".join(random.Random(70).choices("ACGT", k=t))
        seq = (core + "A" * q)[:q]
        wing = core + clip if side == "L" else clip + core
        query = seq + tail if side == "L" else tail + seq
        a, b = (0, 0) if side == "L" else (len(tail), len(clip))
        f = ["r", len(query), a, a + q, "+", side, len(wing), b, b + t, 0, 0, mq, "cg:Z:" + cigar]
        return db.project(f, query, wing, side, 500, platform, edge_rescue=rescue)

    def test_long_ont_floor_is_bounded(self):
        self.assertTrue(self.project("1300X8700=", mq=40)["ont_edge_calibrated"])
        self.assertIsNone(self.project("1301X8699="))
        self.assertIsNone(self.project("1300X8700=", mq=39))
        self.assertIsNone(self.project("1100X8899="))
        for platform in ("external", "hifi"):
            self.assertIsNone(self.project("501X9499=", platform=platform))
            self.assertIsNone(self.project("9989=11X", platform=platform))

    def test_terminal_windows_and_indels(self):
        self.assertIsNotNone(self.project("4500=80X220=36X164="))
        self.assertIsNotNone(self.project("4800=50X150="))
        self.assertIsNone(self.project("4800=66X134="))
        self.assertIsNone(self.project("4799=36X164="))
        for op in "ID":
            self.assertIsNotNone(self.project(f"5000=5{op}"))
            self.assertIsNotNone(self.project(f"5{op}5000=", side="R"))
            self.assertIsNone(self.project(f"5000=6{op}"))
            self.assertIsNone(self.project(f"5000=1{op}", platform="hifi"))
            self.assertIsNone(self.project(f"5000=1{op}", mq=39))

    def test_clip_error_budget_not_chimeric_tail(self):
        for side in "LR":
            self.assertEqual(self.project("5000=", side=side, clip="ACGT", tail="AGGA")["clip_mode"], "tolerant_clip")
            self.assertIsNone(self.project("5000=", side=side, clip="ACGT", tail="AGGA", platform="hifi"))
        self.assertIsNotNone(self.project("5000=", clip="A" * 208, tail="A" * 152 + "G" * 56))
        for n in (25, 208):
            self.assertIsNone(self.project("5000=", clip="A" * n, tail="G" * n))

    def test_low_mapq_is_opt_in_with_strict_floors_and_no_satellites(self):
        self.assertIsNone(self.project("5000=", mq=0))
        for platform, errors in (("ont", 210), ("hifi", 90), ("external", 60)):
            opts = dict(mq=0, platform=platform, rescue=True)
            self.assertIsNotNone(self.project(f"{errors}X{3000-errors}=", **opts))
            self.assertIsNone(self.project(f"{errors+1}X{2999-errors}=", **opts))
            self.assertIsNone(self.project("2999=", **opts))
            self.assertIsNone(self.project("3000=", clip="C" * 201, tail="C" * 201, **opts))
            self.assertIsNone(self.project("3000=", str_wing=True, **opts))


class RescueTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        rng = random.Random(11)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        self.left, self.right, self.insert = dna(6100), dna(5400), dna(1097)
        self.read = self.left + self.insert + self.right
        self.wings = (self.read + dna(2000) + self.left, self.right + dna(2000) + self.read)
        self.base = SimpleNamespace(out=self.root, edge=500, thread=1,
                                    seqleft=self.root / "seqleft.fasta", seqright=self.root / "seqright.fasta")
        for path, wing in zip((self.base.seqleft, self.base.seqright), self.wings):
            path.write_text(">w\n" + wing + "\n")
        self.search = SimpleNamespace(status="exhausted", winner=None, families={}, max_length=10000)

    def row(self, name, n=1097, platform="ont", bp=5000, identity=0.985):
        return dict(id=name, molecule_id=name, platform=platform, length=n, anchor_mode=db.EDGE_RESCUE,
                    anchors=[dict(bp=bp, identity=identity, mapq=0)] * 2, seq=self.insert[:n])

    def test_only_one_ordered_cut_pair(self):
        sides = {"L": [dict(strand="+", cut=6100)], "R": [dict(strand="+", cut=7197)]}
        def candidate(budget=None):
            return db._edge_candidate("q", (self.read, 0), "ont", sides, budget)
        self.assertEqual(candidate()["seq"], self.insert)
        self.assertIsNone(candidate(1096))
        sides["R"].append(dict(strand="+", cut=7297))
        self.assertIsNone(candidate(1097))
        sides["R"] = [dict(strand="-", cut=7197), dict(strand="+", cut=6000)]
        self.assertIsNone(candidate())

    def test_tight_bands_conflicts_and_strong_single(self):
        a = self.row("a", platform="hifi")
        self.assertIsNotNone(db.choose_reads([a]))
        self.assertIsNone(db.choose_reads([self.row("b")]))
        self.assertIsNone(db.choose_reads([self.row("b", platform="hifi", bp=4999)]))
        self.assertIsNone(db.choose_reads([self.row("b", platform="hifi", identity=0.984)]))
        self.assertIsNone(db.choose_reads([a, self.row("b", 1148)]))
        self.assertIsNone(db.choose_reads([a, self.row("b"), self.row("c", 1300), self.row("d", 1300)]))
        for n, delta in ((1097, 50), (5000, 100)):
            self.assertIsNotNone(db.choose_reads([self.row("x", n), self.row("y", n + delta)]))
            self.assertIsNone(db.choose_reads([self.row("x", n), self.row("y", n + delta + 1)]))

    def test_two_originals_and_polish_required(self):
        prepared = self.root / "processed_reads"
        prepared.mkdir()
        (prepared / "manifest.json").write_text(json.dumps({"normalized_ids": {"ont": "id"}}))
        with gzip.open(prepared / "read_ids.tsv.gz", "wt") as out:
            out.write("converted_id\toriginal_id\na\tdup\nb\tdup\nc\tindependent\n")
        rows = [self.row(x) for x in "abc"]
        self.assertIsNone(db.choose_reads(db.original_molecules(rows[:2], self.base)))
        choice = db.choose_reads(db.original_molecules(rows, self.base))
        self.assertEqual(len(choice[1]), 2)
        def decision(method, seq=self.insert):
            return db.assess_read_bridge(*choice, self.wings, seq, method)["decision"]
        self.assertEqual(decision("consensus_drift_rejected"), "diagnostic_only")
        self.assertEqual(decision("racon", self.insert[:-60]), "diagnostic_only")
        for method in db.CONSENSUS_METHODS:
            self.assertEqual(decision(method), "pass")

    def test_severe_dispersion_and_satellite_withheld_even_after_polish(self):
        group = [self.row("a"), self.row("b")]
        def reason(alt):
            return db.assess_read_bridge(group[0], group, alt, self.wings, group[0]["seq"],
                                         "unanimous_full_span_consensus")["reason"]
        self.assertEqual(reason([dict(lengths=[100 * 2**i]) for i in range(10)]), db.SLIPPAGE_REASON)
        group[0]["seq"] = "A" * 1097
        self.assertEqual(reason([]), db.SLIPPAGE_REASON)

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_interior_copy_reverse_hifi_batch_replay_no_pool_rescan(self):
        pool = self.root / "hifi.fa"
        pool.write_text(">q\n" + db.rc(self.read) + "\n>irrelevant\n" + "A" * 1000 + "\n")
        jobs = [dict(job_name="g", job_dir=self.root)]
        calls = []
        real = db._run_minimap2_job
        def spy(job, *args, **kw):
            calls.append(job[0])
            if ".edge." in job[0]:
                self.assertEqual([k for k, _ in db.fasta(job[2])], ["q"])
                self.assertEqual(job[5], ("--secondary=yes", "-N", "10", "-p", "0.5", "-c", "--eqx"))
            return real(job, *args, **kw)
        with patch.object(db, "_run_minimap2_job", side_effect=spy), \
             patch.object(db, "_extract_fasta_records", wraps=db._extract_fasta_records) as extract:
            db.batch_read_plan(jobs, self.root, 500, 10000, 1, self.root, pools=[("hifi", pool)])
        self.assertEqual(extract.call_count, 1)
        self.assertEqual(sum(".pass1." in c for c in calls), 1)
        self.assertEqual(sum(".edge." in c for c in calls), 2)
        self.assertFalse(any("polish" in c for c in calls))
        self.base.read_bridge_plan = self.root / "read-bridge-plan.json"
        self.base.reads_info = {"working_hifi": pool}
        row, evidence = db.read_bridge(self.search, self.base, self.wings)
        self.assertEqual((row["strand"], row["seq"]), ("-", self.insert))
        self.assertEqual(row["anchors"][0]["target"][1], len(self.wings[0]))
        self.assertEqual(evidence["source"]["anchor_mode"], db.EDGE_RESCUE)
        self.assertTrue(evidence["assessment"]["edge_single"])

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_ont_delivery_requires_polished_independent_molecules(self):
        pool = self.root / "ont.fa"
        self.base.reads_info = {"working_ont": pool}
        pool.write_text(">one\n" + self.read + "\n")
        with patch.object(db, "_recruit_polishing_pointers") as recruit:
            self.assertIsNone(db.read_bridge(self.search, self.base, self.wings))
            pool.write_text(">one\n" + self.read + "\n>two\n" + db.rc(self.read) + "\n")
            _, evidence = db.read_bridge(self.search, self.base, self.wings)
            self.assertEqual(evidence["polish_method"], "unanimous_full_span_consensus")
            self.assertTrue(evidence["assessment"]["edge_agreement"])
            with patch.object(db, "polish", return_value=(self.insert, "no_unique_polishing_alignments")):
                self.assertIsNone(db.read_bridge(self.search, self.base, self.wings))
            self.assertEqual(self.search.diagnostic_bridge["assessment"]["reason"], "gap_edge_no_consensus")
            recruit.assert_not_called()

    def test_truncated_library_veto_and_cleanup_on_mapper_failure(self):
        votes = [("hifi", {"g": {"one": (self.read, 0)}})]
        with patch.object(db, "_run_minimap2_wave", side_effect=RuntimeError("mapper failed")) as wave:
            def run(libs):
                return db._rescue_edges({}, libs, {"g": self.wings}, 500, None, 1, self.root, False)
            self.assertFalse(run(votes + [("ont", {"g": None})]))
            wave.assert_not_called()
            with self.assertRaisesRegex(RuntimeError, "mapper failed"):
                run(votes)
        self.assertEqual(db._SCRATCH_BUDGET.reserved_bytes(self.root), 0)
        self.assertFalse(any(p.is_dir() for p in self.root.iterdir()))

    def test_solved_in_other_library_never_remapped(self):
        def scan(pool, wings, platform, *args, _edge_pending, **kwargs):
            if platform == "ont":
                _edge_pending["g"] = {"q": (self.read, 0)}
                return {}
            return {"g": [{"id": "normal"}]}
        pools = [("ont", self.base.seqleft), ("hifi", self.base.seqright)]
        with patch.object(db, "scan", side_effect=scan), patch.object(db, "_run_minimap2_wave") as wave:
            for parallel in (True, False):
                found = db.scan_libraries(pools, {"g": self.wings}, 500, None, 2, self.root, parallel=parallel)
                self.assertEqual(found["g"], [{"id": "normal"}])
            wave.assert_not_called()
