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

    def test_calibrated_edge_singletons_selection_and_delivery(self):
        for platform, lengths, identities, clip, accept in (
            ("hifi", (6451, 4747), (.9972, .9918), 0, True),
            ("hifi", (3800, 4747), (.9972, .9918), 0, False),
            ("hifi", (6000, 4000), (.985, .985), 200, True),
            ("hifi", (5999, 4000), (.985, .985), 0, False),
            ("hifi", (6500, 3999), (.985, .985), 0, False),
            ("hifi", (6451, 4747), (.9972, .9918), 201, False),
            ("ont", (7986, 7985), (.9934, .9956), 0, True),
            ("ont", (7000, 7000), (.99, .99), 50, True),
            ("ont", (6000, 6000), (.9934, .9956), 0, False),
            ("ont", (7986, 7985), (.9934, .97), 0, False),
            ("ont", (7986, 7985), (.9934, .9956), 100, False),
        ):
            with self.subTest(platform=platform, lengths=lengths, ids=identities, clip=clip):
                row = self.row("a", platform=platform)
                row["anchors"] = [dict(bp=n, identity=i, mapq=60, clip=c)
                                  for n, i, c in zip(lengths, identities, (0, clip))]
                self.assertEqual(db.choose_reads([row]) is not None, accept)
                metrics = db.assess_read_bridge(row, [row], [], self.wings, self.insert, "unpolished")
                self.assertEqual(metrics["edge_single"], accept)
                self.assertEqual(metrics["decision"] == "pass", accept)
                if accept:
                    for veto in (dict(severe_dispersion=True),
                                 dict(seed_top10_5mer_fraction=db.REPEAT_TOP_KMER_FRAC)):
                        self.assertEqual(db._read_decision(dict(metrics, **veto), "unpolished")["reason"],
                                         db.SLIPPAGE_REASON)

    def test_asymmetric_ordinary_singleton_both_directions(self):
        unique = dict(bp=10491, mapq=60, identity=.9665, clip=0)
        other = dict(bp=24036, mapq=29, identity=.9906, clip=0)
        row = self.row("a")
        del row["anchor_mode"]
        for left, right, accept in (
            (unique, other, True), (other, unique, True),
            (dict(unique, mapq=50, bp=5000, identity=.95),
             dict(other, mapq=20, bp=10000, identity=.97, clip=50), True),
            (dict(unique, mapq=40), other, False), (dict(unique, bp=4000), other, False),
            (dict(unique, identity=.949), other, False), (unique, dict(other, bp=4000), False),
            (unique, dict(other, clip=51), False), (unique, dict(other, identity=.969), False),
            (unique, dict(other, mapq=19), False),
        ):
            with self.subTest(left=left, right=right):
                row["anchors"] = [left, right]
                self.assertEqual(db._has_usable_ordinary([row]), accept)
                choice = db.choose_reads([row])
                self.assertEqual(choice is not None, accept)
                if choice:
                    metrics = db.assess_read_bridge(*choice, self.wings, self.insert, "unpolished")
                    self.assertEqual(metrics["decision"], "pass")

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
    def test_ultraclean_ont_single_survives_edge_mapping_and_final_delivery(self):
        rng = random.Random(72)
        left = "".join(rng.choices("ACGT", k=7986))
        right = "".join(rng.choices("ACGT", k=7985))
        read = left + self.insert + right
        wings = (read + self.left + left, right + self.right + read)
        for path, wing in zip((self.base.seqleft, self.base.seqright), wings):
            path.write_text(">w\n" + wing + "\n")
        pool = self.root / "ont.fa"
        pool.write_text(">one\n" + read + "\n")
        self.base.reads_info = {"working_ont": pool}
        row, evidence = db.read_bridge(self.search, self.base, wings)
        self.assertEqual(row["seq"], self.insert)
        self.assertTrue(evidence["assessment"]["edge_single"])
        self.assertEqual(evidence["assessment"]["decision"], "pass")
        self.assertIn("ONT", evidence["selection_reason"])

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

    def test_cleanup_on_mapper_failure_and_empty_batch_no_cross_library_veto(self):
        votes = [("hifi", {"g": {"one": (self.read, 0)}})]
        with patch.object(db, "_run_minimap2_wave", side_effect=RuntimeError("mapper failed")) as wave:
            def run(libs):
                return db._rescue_edges({}, libs, {"g": self.wings}, 500, None, 1, self.root, False)
            # An empty/None batch in another library must not veto valid HiFi rescue.
            with self.assertRaisesRegex(RuntimeError, "mapper failed"):
                run(votes + [("ont", {"g": None})])
            self.assertEqual(wave.call_count, 1)
            with self.assertRaisesRegex(RuntimeError, "mapper failed"):
                run(votes)
        self.assertEqual(db._SCRATCH_BUDGET.reserved_bytes(self.root), 0)
        self.assertFalse(any(p.is_dir() for p in self.root.iterdir()))

    def test_high_coverage_edge_rescue_keeps_deterministic_top_k(self):
        # >128 Pass-1 dual-edge reads (routine on 50-100x WGS) must retain the
        # deterministic Top-128 ranked by flank span/identity/clip, never fail closed.
        pool = self.root / "highcov.fa"
        n_reads = db.MAX_EDGE_READS + 40
        wing_l, wing_r = self.wings
        # Give reads 0..127 higher identity (99%) than 128..167 (95%) with identical length.
        lines = []
        pool_text = []
        for i in range(n_reads):
            rid = f"r{i:04d}"
            pool_text.append(f">{rid}\n{self.read}\n")
            ident_n = 7920 if i < db.MAX_EDGE_READS else 7600
            # L hit near right end of wing_l, R hit near left end of wing_r, MAPQ=0
            l_ts, l_te = len(wing_l) - 8000, len(wing_l)
            lines.append(f"{rid}\t{len(self.read)}\t0\t8000\t+\tw0L\t{len(wing_l)}\t{l_ts}\t{l_te}\t{ident_n}\t8000\t0\n")
            lines.append(f"{rid}\t{len(self.read)}\t{len(self.read)-8000}\t{len(self.read)}\t+\tw0R\t{len(wing_r)}\t0\t8000\t{ident_n}\t8000\t0\n")
        pool.write_text("".join(pool_text))
        expected = {f"r{i:04d}" for i in range(db.MAX_EDGE_READS)}

        for reverse in (False, True):
            paf_lines = list(reversed(lines)) if reverse else list(lines)
            pending = {}

            def fake_wave(jobs, *args, **kwargs):
                for _name, _t, _q, out_paf, *_ in jobs:
                    Path(out_paf).write_text("".join(paf_lines))

            with patch.object(db, "_run_minimap2_wave", side_effect=fake_wave):
                db.scan(pool, {"g": self.wings}, "ont", 500, 10000, 1, self.root,
                        parallel=False, _edge_pending=pending)
            self.assertIn("g", pending)
            self.assertIsNotNone(pending["g"])
            self.assertEqual(set(pending["g"]), expected)

    def test_unusable_weak_ordinary_singleton_allows_edge_rescue_but_usable_ordinary_bars_it(self):
        weak_ord = dict(
            id="weak1", molecule_id="weak1", platform="ont", length=1200,
            anchors=[dict(bp=2200, identity=0.92, mapq=22, clip=0)] * 2,
            seq=self.insert[:1000] + "A" * 200,
        )
        strong_ord = dict(
            id="strong1", molecule_id="strong1", platform="hifi", length=1200,
            anchors=[dict(bp=5000, identity=0.99, mapq=60, clip=0)] * 2,
            seq=self.insert[:1000] + "A" * 200,
        )
        rescue_rows = [self.row("e1"), self.row("e2")]

        # Weak unchoosable ordinary singleton does NOT block rescue in choose_reads / original_molecules / _rescue_edges.
        self.assertFalse(db._has_usable_ordinary([weak_ord]))
        combined = db.original_molecules([dict(weak_ord), *(dict(r) for r in rescue_rows)], self.base)
        choice = db.choose_reads(combined)
        self.assertIsNotNone(choice)
        self.assertEqual(choice[0]["anchor_mode"], db.EDGE_RESCUE)

        with patch.object(db, "_map_edges", return_value={}) as map_edges:
            db._rescue_edges({"g": [weak_ord]}, [("ont", {"g": {"q": (self.read, 0)}})],
                             {"g": self.wings}, 500, None, 1, self.root, False)
            map_edges.assert_called_once()

        # Usable ordinary (strong singleton OR conflicting multi-read cluster) bars rescue completely.
        self.assertTrue(db._has_usable_ordinary([strong_ord]))
        choice2 = db.choose_reads(db.original_molecules([dict(strong_ord), *(dict(r) for r in rescue_rows)], self.base))
        self.assertIsNotNone(choice2)
        self.assertNotIn("anchor_mode", choice2[0])
        with patch.object(db, "_map_edges") as map_edges:
            db._rescue_edges({"g": [strong_ord]}, [("ont", {"g": {"q": (self.read, 0)}})],
                             {"g": self.wings}, 500, None, 1, self.root, False)
            map_edges.assert_not_called()

    def test_calibrated_ont_end_allows_verified_negative_gap_overlap(self):
        # Mirror 02_ZS11 A01.3: a long high-MAPQ ONT anchor with a 4-bp clip containing
        # 1 base error (3/4 match -> ont_edge_calibrated=True) must still enter
        # verified_original_overlap and succeed when the original flanks genuinely overlap.
        rng = random.Random(2026)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        unique_l = dna(4000)
        overlap = dna(2500) + "ACGT"
        unique_r = dna(4000)
        wing_l = unique_l + overlap
        wing_r = overlap + unique_r
        # Read spans the merged locus (unique_l + overlap + unique_r) with 1 SNP in the last 4 bp of overlap.
        read = unique_l + overlap[:-4] + "AGGT" + unique_r
        pool = self.root / "a01_3.fa"
        pool.write_text(f">ont1\n{read}\n")

        l_aligned = len(wing_l) - 4
        r_aligned = len(wing_r)
        p1_paf = (
            f"ont1\t{len(read)}\t0\t{l_aligned}\t+\tw0L\t{len(wing_l)}\t0\t{l_aligned}\t{l_aligned}\t{l_aligned}\t60\n"
            f"ont1\t{len(read)}\t{len(unique_l)}\t{len(read)}\t+\tw0R\t{len(wing_r)}\t0\t{r_aligned}\t{r_aligned-1}\t{r_aligned}\t60\n"
        )
        p2_l_paf = (
            f"ont1\t{len(read)}\t0\t{l_aligned}\t+\tw0L\t{len(wing_l)}\t0\t{l_aligned}\t{l_aligned}\t{l_aligned}\t60\tcg:Z:{l_aligned}=\n"
        )
        p2_r_cigar = f"{len(overlap)-3}=1X{len(unique_r)+2}="
        p2_r_paf = (
            f"ont1\t{len(read)}\t{len(unique_l)}\t{len(read)}\t+\tw0R\t{len(wing_r)}\t0\t{r_aligned}\t{r_aligned-1}\t{r_aligned}\t60\tcg:Z:{p2_r_cigar}\n"
        )

        def fake_wave(jobs, *args, **kwargs):
            for name, _t, _q, out_paf, *_ in jobs:
                if ".pass1." in name:
                    Path(out_paf).write_text(p1_paf)
                elif ".pass2.map-ont.L" in name:
                    Path(out_paf).write_text(p2_l_paf)
                elif ".pass2.map-ont.R" in name:
                    Path(out_paf).write_text(p2_r_paf)
                else:
                    Path(out_paf).write_text("")

        with patch.object(db, "_run_minimap2_wave", side_effect=fake_wave):
            found = db.scan(pool, {"A01.3": (wing_l, wing_r)}, "ont", 500, 10000, 1, self.root, parallel=False)
        self.assertEqual(len(found["A01.3"]), 1)
        cand = found["A01.3"][0]
        self.assertTrue(cand["anchors"][0]["ont_edge_calibrated"])
        self.assertEqual(cand["length"], -len(overlap))
        self.assertEqual((cand["right_trim"], cand["left_overlap"]), (len(overlap), len(overlap)))

        # Unproven (non-homologous) negative overlap is still rejected even with calibrated ONT end.
        bad_wing_r = dna(len(overlap)) + unique_r
        with patch.object(db, "_run_minimap2_wave", side_effect=fake_wave):
            found_bad = db.scan(pool, {"bad": (wing_l, bad_wing_r)}, "ont", 500, 10000, 1, self.root, parallel=False)
        self.assertEqual(found_bad["bad"], [])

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

    def test_read_bridge_polishing_reads_not_rescanned_by_scan_libraries(self):
        import json

        rng = random.Random(20261229)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        wL = dna(11000)
        wR = dna(11000)
        ins = dna(4000)
        cand_seq = wL + ins + wR
        polish_seqs = [wL[-1500:] + ins + wR[:1500] for _ in range(5)]
        for path, seq in zip((self.base.seqleft, self.base.seqright), (wL, wR)):
            path.write_text(">w\n" + seq + "\n")
        prepared = self.root / "processed_reads"
        prepared.mkdir()
        ont_pool = prepared / "ont_reads.fa"
        hifi_pool = prepared / "hifi_reads.fa"
        ont_pool.write_text(f">span1\n{cand_seq}\n")
        hifi_pool.write_text("".join(f">pol{i}\n{s}\n" for i, s in enumerate(polish_seqs)))
        ont_off = dict((k, off) for k, _, off in db.located_fasta(ont_pool))
        hifi_off = dict((k, off) for k, _, off in db.located_fasta(hifi_pool))

        plan_path = self.root / "read-bridge-plan.json"
        plan_path.write_text(json.dumps({
            "schema": "degap-read-bridge-plan-v2",
            "wings": [db.sha(wL), db.sha(wR)],
            "pools": {
                "ont": db._pool_binding(ont_pool),
                "hifi": db._pool_binding(hifi_pool),
            },
            "candidates": [{
                "id": "span1",
                "platform": "ont",
                "start": len(wL),
                "end": len(wL) + len(ins),
                "strand": "+",
                "length": len(ins),
                "sha256": db.sha(ins),
                "record_offset": ont_off["span1"],
                "molecule_sha256": db.sha(cand_seq),
                "molecule_length": len(cand_seq),
                "anchors": [
                    dict(bp=10500, identity=0.9901, mapq=60, clip=0),
                    dict(bp=10500, identity=0.9954, mapq=60, clip=0),
                ],
            }],
            "polishing_reads": [
                {
                    "platform": "hifi",
                    "id": f"pol{i}",
                    "record_offset": hifi_off[f"pol{i}"],
                    "sha256": db.sha(s),
                    "pool": "working",
                }
                for i, s in enumerate(polish_seqs)
            ],
        }))
        self.base.read_bridge_plan = str(plan_path)
        seen_polish_local = {}

        def fake_polish(seed, group, local, *args, **kwargs):
            seen_polish_local.update(local)
            return seed["seq"], "racon"

        with patch.object(db, "scan_libraries", side_effect=AssertionError("polishing_reads must never be re-scanned")), \
             patch.object(db, "polish", side_effect=fake_polish):
            out = db.read_bridge(self.search, self.base, (wL, wR))

        self.assertIsNotNone(out)
        cand, evidence = out
        self.assertEqual(cand["id"], "span1")
        self.assertEqual(evidence["assessment"]["decision"], "pass")
        for i in range(len(polish_seqs)):
            self.assertIn(("hifi", f"pol{i}"), seen_polish_local)
        self.assertIn(("ont", "span1"), seen_polish_local)

    def test_read_bridge_unverified_negative_overlap_cannot_shadow_positive_bridge(self):
        import json

        rng = random.Random(20261230)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        # Completely distinct left/right flanks -> NO genuine negative overlap exists!
        wL = dna(11000)
        wR = dna(11000)
        ins = dna(6000)
        pos_seq = wL + ins + wR
        fake_neg_seq = wL + dna(1200) + wR
        for path, seq in zip((self.base.seqleft, self.base.seqright), (wL, wR)):
            path.write_text(">w\n" + seq + "\n")
        prepared = self.root / "processed_reads"
        prepared.mkdir()
        ont_pool = prepared / "ont_reads.fa"
        ont_pool.write_text(f">bad_neg\n{fake_neg_seq}\n>good_pos\n{pos_seq}\n")
        offs = dict((k, off) for k, _, off in db.located_fasta(ont_pool))

        neg_slice = fake_neg_seq[len(wL):len(wL) + 1200]
        plan_path = self.root / "read-bridge-plan.json"
        plan_path.write_text(json.dumps({
            "schema": "degap-read-bridge-plan-v2",
            "wings": [db.sha(wL), db.sha(wR)],
            "pools": {"ont": db._pool_binding(ont_pool)},
            "candidates": [
                {
                    "id": "bad_neg",
                    "platform": "ont",
                    "start": len(wL),
                    "end": len(wL) + 1200,
                    "strand": "+",
                    "length": -1200,
                    "right_trim": 1200,
                    "left_overlap": 1200,
                    "sha256": db.sha(neg_slice),
                    "record_offset": offs["bad_neg"],
                    "molecule_sha256": db.sha(fake_neg_seq),
                    "molecule_length": len(fake_neg_seq),
                    "anchors": [
                        dict(bp=10500, identity=0.99, mapq=60, clip=0),
                        dict(bp=10500, identity=0.99, mapq=60, clip=0),
                    ],
                },
                {
                    "id": "good_pos",
                    "platform": "ont",
                    "start": len(wL),
                    "end": len(wL) + len(ins),
                    "strand": "+",
                    "length": len(ins),
                    "sha256": db.sha(ins),
                    "record_offset": offs["good_pos"],
                    "molecule_sha256": db.sha(pos_seq),
                    "molecule_length": len(pos_seq),
                    "anchors": [
                        dict(bp=10400, identity=0.9901, mapq=60, clip=0),
                        dict(bp=10800, identity=0.9954, mapq=60, clip=0),
                    ],
                },
            ],
            "polishing_reads": [],
        }))
        self.base.read_bridge_plan = str(plan_path)
        with patch.object(db, "polish", side_effect=lambda seed, *a, **kw: (seed["seq"], "unpolished")):
            out = db.read_bridge(self.search, self.base, (wL, wR))

        self.assertIsNotNone(out, "Unverified negative overlap must not shadow valid positive bridge")
        cand, evidence = out
        self.assertEqual(cand["id"], "good_pos")
        self.assertEqual(cand["length"], len(ins))
        self.assertEqual(evidence["assessment"]["decision"], "pass")
