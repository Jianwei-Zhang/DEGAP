import json
from pathlib import Path
import random
import shutil
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import DirectBridge as db
from TandemTail import genomic_unique
from DirectBridge import (
    batch_plan,
    choose_reads,
    external_winners,
    fasta,
    plan_winner,
    project,
    rc,
    scan,
    sha,
)
from ExtensionFamilies import FamilySearch, AttemptResult
from FamilyGap import run_gap
from FamilyResult import load_result
from OutputRetention import clean_job
from FamilyTools import content_hash


class BridgeTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        r = random.Random(31)
        dna = lambda n: "".join(r.choices("ACGT", k=n))
        self.left = dna(6200)
        self.right = dna(6500)
        self.bridge = "AT" * 16500
        self.paths = []
        for k, s in [("left", self.left), ("right", self.right)]:
            p = self.root / (k + ".fa")
            p.write_text(">" + k + "\n" + s + "\n")
            self.paths.append(p)
        self.job = self.root / "job"
        self.job.mkdir()
        self.base = SimpleNamespace(
            out=str(self.job),
            seqleft=str(self.paths[0]),
            seqright=str(self.paths[1]),
            edge=500,
            thread=1,
            data_type="ont",
            MaximumExtensionRound=10,
            MaximunExtensionLength=500000,
        )

    def pool(self, values):
        p = self.root / "pool.fa"
        p.write_text("".join(">" + k + "\n" + s + "\n" for k, s in values))
        return p

    def run_with(self, worker):
        with (
            patch("FamilyGap.prepare_context", return_value={"code": {}, "tools": {}}),
            patch("FamilyGap.SingleRound", return_value=worker),
        ):
            return run_gap(self.base).result

    @unittest.skipUnless(
        shutil.which("minimap2") and shutil.which("nucmer"),
        "native alignment tools required",
    )
    def test_round_zero_reverse_external_and_cleanup(self):
        full = self.left + self.bridge + self.right
        pool = self.pool([("donor", rc(full)), ("other", full)])
        for f, k in zip(self.paths, ("left", "right")):
            shutil.copy(f, self.job / f"seq{k}.fasta")
        jobs = [dict(job_name="g", job_dir=str(self.job))]
        batch_plan(jobs, pool, 500, 500000, 1, self.root)
        self.base.bridge_plan = self.job / "bridge-input.json"
        plan = json.loads(self.base.bridge_plan.read_text())
        self.assertEqual(
            plan_winner(plan, (self.left, self.right), 500, 500000)[1]["source"]["id"],
            "donor",
        )
        v = self.run_with(lambda *args: self.fail("extension preempted Round 0"))
        self.assertEqual(
            (v["status"], v["total_rounds"], v["bridge_method"]),
            ("closed", 0, "external_contig_bridge"),
        )
        self.assertEqual(v["bridge"]["source"]["strand"], "-")
        self.assertEqual(len(v["alternative_candidates"]), 1)
        clean_job(self.job, 1, "gapfiller")
        self.assertEqual(load_result(self.job), v)
        self.assertEqual(next(fasta(self.job / v["final_sequence"]))[1], full)
        self.assertEqual(
            next(fasta(self.job / v["integration_sequence"]))[1], self.bridge
        )

    def test_distinct_sequences_with_one_selected_id_are_not_silently_merged(self):
        from DirectBridge import read_bridge
        reads = self.job / "attempts/0/1/reads"
        reads.mkdir(parents=True)
        files = {}
        for filename, text in [("ont.kmer.Reads.left.fa", "ACGT" * 50),
                               ("ont.extensionReads.left.fa", "ACGT" * 15)]:
            f = reads / filename
            f.write_text(">donor\n" + text + "\n")
            files[filename] = content_hash(f)
        (reads / "stage.json").write_text(json.dumps({"files": files}))
        search = SimpleNamespace(winner=None, status="exhausted", order={"L": 0},
                                 families={"L": SimpleNamespace(key="L", attempts=1)})
        with self.assertRaisesRegex(ValueError, "Conflicting molecule sequences: donor"):
            read_bridge(search, self.base, None)

    @unittest.skipUnless(
        shutil.which("minimap2") and shutil.which("nucmer"),
        "native alignment tools required",
    )
    def test_single_read_captured_twice_after_both_backoffs(self):
        from ExtensionFamilies import atomic_json

        def no_contigs(family, path):
            for name in ("assembly", "reads"):
                (path / name).mkdir(parents=True, exist_ok=True)
            seq = path / "reads" / "ont.extensionReads.left.fa"
            seq.write_text(
                ">original_read\n" + self.left + self.bridge + self.right + "\n"
            )
            atomic_json(
                path / "reads" / "stage.json", dict(files={seq.name: content_hash(seq)})
            )
            atomic_json(
                path / "assembly" / "stage.json",
                dict(state=dict(stop_reason="no_extension_contigs")),
            )
            return (
                AttemptResult(stop_reason="no_extension_contigs")
                if family.anchor_backoff
                else AttemptResult(retry_reason="terminal_anchor_backoff")
            )

        v = self.run_with(no_contigs)
        self.assertEqual(
            (v["total_rounds"], v["status"], v["support_reads"], v["bridge_method"]),
            (4, "closed", 1, "spanning_read_single"),
        )
        self.assertEqual(v["bridge"]["polish_method"], "no_independent_polishing_reads")

    @unittest.skipUnless(
        shutil.which("minimap2") and shutil.which("nucmer"),
        "native alignment tools required",
    )
    def test_two_length_modes_publish_hifi_consensus(self):
        from ExtensionFamilies import atomic_json

        def no_contigs(family, path):
            for name in ("assembly", "reads"):
                (path / name).mkdir(parents=True, exist_ok=True)
            hashes = {}
            for platform, n, insert in [
                ("hifi", 2, self.bridge),
                ("ont", 3, "AT" * 11800),
            ]:
                seq = path / "reads" / (platform + ".extensionReads.left.fa")
                seq.write_text(
                    "".join(
                        ">"
                        + platform
                        + str(i)
                        + "\n"
                        + self.left
                        + insert
                        + self.right
                        + "\n"
                        for i in range(n)
                    )
                )
                hashes[seq.name] = content_hash(seq)
            atomic_json(path / "reads" / "stage.json", dict(files=hashes))
            atomic_json(
                path / "assembly" / "stage.json",
                dict(state=dict(stop_reason="no_extension_contigs")),
            )
            return AttemptResult(stop_reason="no_extension_contigs")

        v = self.run_with(no_contigs)
        self.assertEqual(
            (v["status"], v["support_reads"], v["bridge_method"]),
            ("closed", 2, "spanning_read_consensus"),
        )
        self.assertEqual(v["alternative_clusters"][0]["lengths"], [23600] * 3)
        clean_job(self.job, 1, "gapfiller")
        self.assertEqual(
            next(fasta(self.job / v["integration_sequence"]))[1], self.bridge
        )

    @unittest.skipUnless(shutil.which("minimap2"), "native mapper required")
    def test_consensus_uses_independent_insertion_paths(self):
        from DirectBridge import polish

        seed = dict(seq=self.left, id="a", length=len(self.left), platform="hifi")
        text = self.left[:3100] + "ACG" + self.left[3100:]
        group = [seed, dict(seed, id="b", seq=text), dict(seed, id="c", seq=text)]
        real = shutil.which
        with patch(
            "shutil.which", side_effect=lambda k: None if k == "racon" else real(k)
        ):
            self.assertEqual(
                polish(seed, group, {}, 1, self.root), (text, "anchored_poa")
            )

    def test_exact_projection_and_illegal_candidates(self):
        f = ["m", 4200, 0, 4200, "+", "L", 4200, 0, 4200, 4200, 4200, 60, "cg:Z:4200="]
        self.assertIsNotNone(project(f, "A" * 4200, "A" * 4200, "L", 500, "ont"))
        f[11] = 19
        self.assertIsNone(project(f, "A" * 4200, "A" * 4200, "L", 500, "ont"))
        f[11] = 60
        f[6] = 4201
        self.assertIsNone(project(f, "A" * 4200, "A" * 4200 + "T", "L", 500, "ont"))
        if not shutil.which("minimap2"):
            return
        p = self.pool(
            [
                ("one", self.left),
                ("inv", self.left + self.bridge + rc(self.right)),
                ("N", self.left + "N" * 400 + self.right),
            ]
        )
        self.assertFalse(
            scan(p, {"g": (self.left, self.right)}, "ont", 500, 500000, 1, self.root)
        )

    def test_priority_clusters_strong_single_and_global_assignment(self):
        def c(k, p, n, bp=3200):
            return dict(
                id=k,
                platform=p,
                length=n,
                anchors=[dict(bp=bp, mapq=40, identity=0.99)] * 2,
            )

        a, b, c1 = c("x", "ont", 900), c("y", "ont", 904), c("z", "hifi", 1300)
        seed, group, alt = choose_reads([b, c1, a])
        self.assertEqual(
            (seed["id"], len(group), alt[0]["lengths"]), ("z", 1, [900, 904])
        )
        self.assertIsNone(choose_reads([c("w", "ont", 100, 2200)]))
        self.assertEqual(len(choose_reads([a, b])[1]), 2)
        out = external_winners({"g1": [a, b], "g2": [a]})
        self.assertEqual([out[g][0]["id"] for g in ("g1", "g2")], ["y", "x"])

    def test_tolerant_short_clip_and_repeat_tail_projection(self):
        r = random.Random(99)
        dna = lambda n: "".join(r.choices("ACGT", k=n))
        unique = dna(4000)
        # 1) Short clip (<= edge) with 3% ONT errors should pass; chimeric clip must fail.
        clip_wing = dna(100)
        clip_ont = (
            clip_wing[:25] + ("C" if clip_wing[25] != "C" else "G") + clip_wing[26:70]
            + ("T" if clip_wing[70] != "T" else "A") + clip_wing[71:]
        )
        wing = unique + clip_wing
        query_ok = unique + clip_ont + dna(500)
        f = ["m", len(query_ok), 0, 4000, "+", "L", len(wing), 0, 4000, 4000, 4000, 60, "cg:Z:4000="]
        anc = project(f, query_ok, wing, "L", 500, "ont")
        self.assertIsNotNone(anc)
        self.assertEqual((anc["cut"], anc["clip"], anc["clip_mode"]), (4100, 100, "tolerant_clip"))
        query_bad = unique + dna(100) + dna(500)
        self.assertIsNone(project(f, query_bad, wing, "L", 500, "ont"))

        # 2) Long tandem repeat tail (> edge) should project ONLY when boundary + tail are repetitive.
        sat = "AATAT" * 1400  # 7000 bp satellite tail
        wing_sat = unique + sat
        query_sat = unique + sat + "AATAT" * 2000
        f_sat = ["m", len(query_sat), 0, 4000, "+", "L", len(wing_sat), 0, 4000, 4000, 4000, 60, "cg:Z:4000="]
        anc_sat = project(f_sat, query_sat, wing_sat, "L", 500, "ont")
        self.assertIsNotNone(anc_sat)
        self.assertEqual((anc_sat["cut"], anc_sat["clip_mode"]), (len(wing_sat), "repeat_tail"))

        # Skipping 2 kb of unique DNA before the satellite must be REJECTED (mirrors read 434259).
        wing_unique_before_sat = unique + dna(2000) + sat
        query_skip = unique + sat + "AATAT" * 2000
        f_skip = ["m", len(query_skip), 0, 4000, "+", "L", len(wing_unique_before_sat), 0, 4000, 4000, 4000, 60, "cg:Z:4000="]
        self.assertIsNone(project(f_skip, query_skip, wing_unique_before_sat, "L", 500, "ont"))

        # Anchoring SOLELY inside the low-complexity satellite tail of a flank that has unique
        # sequence must be REJECTED (prevents false AATAT-on-AATAT collapses).
        f_rep_only = [
            "m", len(sat), 0, 4000, "+", "L", len(wing_sat), 4000, 8000, 4000, 4000, 60, "cg:Z:4000="
        ]
        self.assertIsNone(project(f_rep_only, sat, wing_sat, "L", 500, "ont"))

    @unittest.skipUnless(
        shutil.which("minimap2") and shutil.which("nucmer"),
        "native alignment tools required",
    )
    def test_kmer_reads_fallback_after_partial_extension_and_repeat_tail(self):
        from ExtensionFamilies import atomic_json

        # Left flank ends in a 6 kb AATAT satellite tail; read spans from unique left through
        # the satellite into unique right. Also simulate a partial round-1 extension on R before
        # stalling, proving fallback still runs and reads *.kmer.Reads.*.fa.
        sat_tail = "AATAT" * 1200  # 6000 bp
        sat_bridge = "AATAT" * 2000  # 10000 bp
        left_with_sat = self.left + sat_tail
        self.paths[0].write_text(">left\n" + left_with_sat + "\n")
        span_read = left_with_sat + sat_bridge + self.right

        def stalled_with_kmer_reads(family, path):
            for name in ("assembly", "reads"):
                (path / name).mkdir(parents=True, exist_ok=True)
            kmer_fa = path / "reads" / f"ont.kmer.Reads.{'left' if family.key == 'L' else 'right'}.fa"
            kmer_fa.write_text(">span_sat_read\n" + span_read + "\n")
            atomic_json(
                path / "reads" / "stage.json",
                dict(files={kmer_fa.name: content_hash(kmer_fa)}),
            )
            if family.key == "R" and family.attempts == 1:
                ext = path / "assembly" / "ext.fa"
                ext.write_text(">ext\n" + "ACGT" * 50 + self.right + "\n")
                atomic_json(path / "assembly" / "stage.json", dict(state=dict(ok=True)))
                return AttemptResult(sequence_path=str(ext))
            atomic_json(
                path / "assembly" / "stage.json",
                dict(state=dict(stop_reason="no_extension_contigs")),
            )
            return AttemptResult(stop_reason="no_extension_contigs")

        v = self.run_with(stalled_with_kmer_reads)
        self.assertEqual((v["status"], v["support_reads"], v["bridge_method"]), ("closed", 1, "spanning_read_single"))
        self.assertEqual(next(fasta(self.job / v["integration_sequence"]))[1], sat_bridge)
        self.assertEqual(next(fasta(self.job / v["final_sequence"]))[1], span_read)

    @unittest.skipUnless(
        shutil.which("minimap2") and shutil.which("nucmer"),
        "native alignment tools required",
    )
    def test_negative_overlap_monomer_echo_pruning_and_path_free_read_plan(self):
        from DirectBridge import batch_read_plan
        import AutoGapfillerPart2 as part2

        # 0) Verify Part2 preserves >=2.5 kb contig islands while merging <2.5 kb islands.
        self.assertEqual(part2.GapDetector.DEFAULT_MERGE_THRESHOLD, 2500)
        rng = random.Random(20261204)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))

        # 1) Homologous ~99.2% negative-gap overlap (5,400 bp with SNPs + 15 bp indel):
        #    Side-independent mapping prevents self-competition MAPQ=0, and publish_search
        #    emits mode="overlap" with empty junction-integration.fa.
        ov_truth = dna(5400)
        mut = list(ov_truth)
        for pos in range(150, 5200, 140):
            mut[pos] = "C" if mut[pos] != "C" else "G"
        right_ov = "".join(mut[:2600]) + "ACGTTGCATGCAAGT" + "".join(mut[2600:])
        u_left = dna(6000)
        u_right = dna(6000)
        wL = u_left + ov_truth
        wR = right_ov + u_right
        donor_mol = u_left + ov_truth + u_right
        donor_pool = self.pool([("neg_donor", donor_mol)])
        res = scan(donor_pool, {"neg": (wL, wR)}, "external", 500, 500000, 1, self.root)
        self.assertEqual(len(res["neg"]), 1)
        cand = res["neg"][0]
        self.assertLess(cand["length"], -5000)
        self.assertEqual(cand["right_trim"], len(right_ov))
        self.assertEqual(cand["left_overlap"], len(ov_truth))

        # 2) Tandem-edge monomer echo pruning (_prune_dominated_anchors):
        #    R starts with a 2,500 bp monomer repeated inside the gap; true bridge spans 7,500 bp into R.
        monomer = dna(2500)
        mut_mono = list(monomer)
        for pos in range(80, 2400, 90):
            mut_mono[pos] = "A" if mut_mono[pos] != "A" else "T"
        gap_monomer = "".join(mut_mono)
        r_unique = dna(5500)
        t_left = dna(6500)
        t_right = monomer + r_unique
        true_span = t_left + dna(1200) + gap_monomer + dna(800) + t_right
        echo_pool = self.pool([("echo_span", true_span)])
        res_echo = scan(echo_pool, {"echo": (t_left, t_right)}, "ont", 500, 500000, 1, self.root)
        self.assertEqual(len(res_echo["echo"]), 1)
        self.assertEqual(res_echo["echo"][0]["seq"], true_span[len(t_left) : len(true_span) - len(t_right)])

        # 3) Path-free batch_read_plan + read_bridge polishing with HiFi support reads:
        preproc = self.root / "01.reads_preprocessor"
        (preproc / "processed_reads").mkdir(parents=True)
        insert_truth = dna(3600)
        noisy = list(insert_truth)
        for pos in (400, 1200, 2400):
            noisy[pos] = "G" if noisy[pos] != "G" else "C"
        ont_span = self.left + "".join(noisy) + self.right
        (preproc / "processed_reads" / "ont_reads.fa").write_text(f">ont1\n{ont_span}\n")
        hifi_reads = [
            (f"hf{i}", self.left[-1200:] + insert_truth + self.right[:1200])
            for i in range(4)
        ]
        (preproc / "processed_reads" / "hifi_reads.fa").write_text(
            "".join(f">{k}\n{s}\n" for k, s in hifi_reads)
        )
        (self.job / "seqleft.fasta").write_text(">left\n" + self.left + "\n")
        (self.job / "seqright.fasta").write_text(">right\n" + self.right + "\n")
        (self.job / "processed_reads").symlink_to((preproc / "processed_reads").resolve())
        jobs = [{"job_name": "g1", "job_dir": str(self.job)}]
        batch_read_plan(jobs, preproc, 500, 500000, 1, self.root)
        rplan_file = self.job / "read-bridge-plan.json"
        rplan_data = json.loads(rplan_file.read_text())
        for meta in rplan_data["pools"].values():
            self.assertNotIn("path", meta)
        self.base.seqleft = str(self.job / "seqleft.fasta")
        self.base.seqright = str(self.job / "seqright.fasta")
        self.base.read_bridge_plan = str(rplan_file)
        self.base.reads_info = {
            "working_ont": str((preproc / "processed_reads" / "ont_reads.fa").resolve()),
            "working_hifi": str((preproc / "processed_reads" / "hifi_reads.fa").resolve()),
        }

        def no_ext(family, path):
            for sub in ("assembly", "reads"):
                (path / sub).mkdir(parents=True, exist_ok=True)
            atomic_json(path / "reads" / "stage.json", dict(files={}))
            atomic_json(path / "assembly" / "stage.json", dict(state=dict(stop_reason="no_extension_contigs")))
            return AttemptResult(stop_reason="no_extension_contigs")

        from ExtensionFamilies import atomic_json

        out = self.run_with(no_ext)
        self.assertEqual(out["status"], "closed")
        if shutil.which("racon"):
            self.assertEqual(next(fasta(self.job / out["integration_sequence"]))[1], insert_truth)


class TandemSpliceTests(unittest.TestCase):
    def test_core_cigar_reverse_liftover_unequal_cn_and_preserved_opposite(self):
        from DirectBridge import _replacement_candidates
        from TandemTail import evaluate_plan, placed, genomic_unique, rc

        r = random.Random(81)
        dna = lambda n: "".join(r.choices("ACGT", k=n))
        left = dna(6500) + "C"
        right = "G" + dna(6499)
        tail = "TA" * 800
        wing = left + tail
        donor = left + "TA" * 1100 + "GGG" + right
        # Insert/delete strictly inside the trusted core. No endpoint projection.
        donor = donor[:4500] + "G" + donor[4500:5100] + donor[5101:]
        n = len(donor)
        k = len(left)
        b = n - len(right)
        for strand, query in [("+", donor), ("-", rc(donor))]:

            def paf(side, ws, a, b, c, d, cigar):
                x, y = (a, b) if strand == "+" else (n - b, n - a)
                return ["m", n, x, y, strand, side, len(ws), c, d, 0, 0, 60, "cg:Z:" + cigar]

            lf = paf("L", wing, 0, k + 30, 0, k + 32, f"4500=1I600=1D{k - 5101 + 30}=2D")
            rf = paf("R", right, b, n, 0, len(right), f"{len(right)}=")
            plans = __import__("collections").defaultdict(dict)
            _replacement_candidates(
                [lf, rf],
                {"L": ("g", "L", wing), "R": ("g", "R", right)},
                query,
                "ont",
                500,
                None,
                {"id": "m"},
                plans,
            )
            (plan,) = plans["g"].values()
            self.assertEqual((plan["left_trim"], plan["right_trim"]), (len(tail), 0))
            self.assertEqual(evaluate_plan(plan, wing, right, query, isolated=True), left + donor[k:])
            with self.assertRaises(ValueError):
                evaluate_plan(plan, wing, right, query)
            with self.assertRaises(ValueError):
                evaluate_plan(plan, wing + "G", right, query, isolated=True)
            with tempfile.TemporaryDirectory() as d:
                baseline = Path(d) / "base"
                baseline.write_text(">chr\n" + wing + "N" * 100 + right + "\n>other\n" + rc(right) + "\n")
                probes = plan["source"]["anchors"][1]["probes"]
                self.assertFalse(placed(probes, genomic_unique(baseline, {w for _, w in probes})))

    def test_diagnostic_plan_survives_serialization_and_requires_global_replay(self):
        import json
        from DirectBridge import _replacement_candidates
        from evaluate_tandem_plan import replay
        from TandemTail import genomic_unique, seal
        from collections import defaultdict

        r = random.Random(921)
        c = "".join(r.choices("ACGT", k=4800)) + "C"
        b = "G" + "".join(r.choices("ACGT", k=5000))
        w = c + "TA" * 700
        q = c + "TA" * 400 + "GGGG" + b
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            base = root / "base.fa"
            base.write_text(">baseline\n" + w + "N" * 100 + b + "\n")
            pool = root / "pool.fa"
            pool.write_text(">m\n" + q + "\n")
            n = len(q)
            fields = [
                ["m", n, 0, len(c), "+", "L", len(w), 0, len(c), 0, 0, 60, f"cg:Z:{len(c)}="],
                ["m", n, n - len(b), n, "+", "R", len(b), 0, len(b), 0, 0, 60, f"cg:Z:{len(b)}="],
            ]
            pending = defaultdict(dict)
            _replacement_candidates(
                fields,
                {"L": ("g", "L", w), "R": ("g", "R", b)},
                q,
                "ont",
                500,
                None,
                dict(id="m", platform="ont", record_offset=0),
                pending,
            )
            (plan,) = pending["g"].values()
            source = plan["source"]
            source["baseline_sha256"] = content_hash(base)
            for a in source["anchors"]:
                a["unique_probes"] = [
                    k for _, k in a["probes"] if k in genomic_unique(base, {w for _, w in a["probes"]})
                ]
            plan.pop("sha256")
            plan["sha256"] = seal(plan)
            plan = json.loads(json.dumps(plan))
            self.assertEqual(replay(plan, w, b, pool, base, 500), q)
            base.write_text(base.read_text() + ">duplicate\n" + b + "\n")
            with self.assertRaises(ValueError):
                replay(plan, w, b, pool, base, 500)

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_native_batch_preserves_unadmitted_allele_as_alternative(self):
        from DirectBridge import batch_plan
        from evaluate_tandem_plan import replay

        rng = random.Random(761)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        core = dna(7000) + "C"
        right = "G" + dna(7000)
        left = core + "TA" * 3800
        query = core + "TA" * 300 + dna(2000) + right
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            pool = root / "donor.fa"
            base = root / "genome.fa"
            pool.write_text(">m\n" + query + "\n")
            base.write_text(">chr\n" + left + "N" * 100 + right + "\n")
            (root / "seqleft.fasta").write_text(">l\n" + left + "\n")
            (root / "seqright.fasta").write_text(">r\n" + right + "\n")
            wins = batch_plan([dict(job_name="g", job_dir=root)], pool, 500, 100000, 1, root, baseline=base)
            self.assertFalse(wins)
            manifest=json.loads((root/'bridge-input.json').read_text());self.assertIsNone(manifest['winner']);plan,=manifest['tandem_alternatives'];self.assertEqual(replay(plan,left,right,pool,base,500),query)

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_native_batch_tandem_alternative_replays_on_ge_1mib_baseline(self):
        """Round-3 #3: Exported source.baseline_sha256 replays on >=1 MiB baseline and rejects mutated baseline."""
        from DirectBridge import batch_plan
        from evaluate_tandem_plan import replay

        rng = random.Random(762)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        core = dna(7000) + "C"
        right = "G" + dna(7000)
        left = core + "TA" * 3800
        query = core + "TA" * 300 + dna(2000) + right
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            pool = root / "donor.fa"
            base = root / "genome_1mib.fa"
            pool.write_text(">m\n" + query + "\n")
            # Pad baseline over 1 MiB with an all-N decoy contig
            base.write_text(">chr\n" + left + "N" * 100 + right + "\n>pad\n" + "N" * 1_050_000 + "\n")
            self.assertGreater(base.stat().st_size, 1024 * 1024)
            (root / "seqleft.fasta").write_text(">l\n" + left + "\n")
            (root / "seqright.fasta").write_text(">r\n" + right + "\n")
            wins = batch_plan([dict(job_name="g", job_dir=root)], pool, 500, 100000, 1, root, baseline=base)
            self.assertFalse(wins)
            manifest = json.loads((root / "bridge-input.json").read_text())
            self.assertIsNone(manifest["winner"])
            plan, = manifest["tandem_alternatives"]
            self.assertEqual(replay(plan, left, right, pool, base, 500), query)
            # Negative control: modifying the baseline must fail replay closed!
            base.write_text(base.read_text() + ">extra\nACGT\n")
            with self.assertRaisesRegex(ValueError, "Original assembly digest mismatch"):
                replay(plan, left, right, pool, base, 500)

    @unittest.skipUnless(shutil.which("minimap2"), "minimap2 required")
    def test_pure_satellite_wing_does_not_livelock_screen(self):
        import time

        sat_wing = "TGTCT" * 10100
        rng = random.Random(909)
        uniq_wing = "".join(rng.choices("ACGT", k=12000))
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            pool = root / "pool.fa"
            pool.write_text(
                f">sat_read\n{'TGTCT' * 2400}\n>uniq_read\n{uniq_wing[1000:11000]}\n"
            )
            t0 = time.monotonic()
            found = scan(pool, {"sat_gap": (sat_wing, uniq_wing)}, "ont", 500, 100000, 1, root)
            elapsed = time.monotonic() - t0
            self.assertLess(elapsed, 5.0)
            self.assertEqual(found, {})

    def test_wing_slice_repetitive_bound_matches_exact_counter(self):
        from DirectBridge import (
            REPEAT_TOP_KMER_FRAC,
            _has_unique_region,
            _top_kmer_fraction,
            _wing_slice_is_repetitive,
        )

        rng = random.Random(2026)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        wings = [
            dna(12000) + ("TGTCT" * 1200) + dna(4000),
            "AT" * 6000,  # pure repeat: _has_unique_region is False
            ("AC" * 1500) + dna(8500) + ("TG" * 2000),
        ]
        for wing in wings:
            has_u = _has_unique_region(wing)
            for ts in range(0, len(wing) - 2200, 1357):
                for span in (2100, 4300, 7900):
                    te = min(len(wing), ts + span)
                    if te - ts < 2000:
                        continue
                    expected = has_u and (_top_kmer_fraction(wing[ts:te]) >= REPEAT_TOP_KMER_FRAC)
                    self.assertEqual(_wing_slice_is_repetitive(wing, ts, te), expected)


class LocusProofTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        rng = random.Random(870)
        self.wings = tuple(''.join(rng.choices('ACGT', k=3010)) for _ in range(2))
        self.pre = self.root/'processed_reads'; self.pre.mkdir()
        self.pool = self.pre/'ont_reads.fa'
        self.span = [3027, 3038]
        self.baseline = self.root/'baseline.fa'
        self.set_baseline()
        self.base = SimpleNamespace(out=self.root, tandem_baseline=self.baseline, gap_span0=self.span,
                                    chromosome='chr', edge=500, thread=1, seqleft=self.root/'seqleft.fasta',
                                    seqright=self.root/'seqright.fasta', reads_info={'working_ont':self.pool})
        for path, wing in zip((self.base.seqleft, self.base.seqright), self.wings):
            path.write_text('>w\n' + wing + '\n')
        self.rows = []
        self.local = {}
        # Two qualifying molecules, one reverse, with an insertion inside the left alignment.
        with self.pool.open('wb') as out:
            for i, length in enumerate([20,20,30,40,50,60,70,80,90,100,120,200]):
                name = f'm{i}'
                seq = 'A' * (length - 1) + ('T' if i == 1 else 'A')
                left, right = self.wings
                oriented = left[:800]+'C'+left[800:]+seq+right if i < 2 else seq
                strand = '-' if i == 1 else '+'
                raw = oriented if strand == '+' else db.rc(oriented)
                n = len(raw)
                def forward(a, b):
                    return [a,b] if strand == '+' else [n-b,n-a]
                cut = len(left)+1 if i < 2 else 0
                anchors = []
                for q, cigar, c in ((forward(0,cut),'800=1I2210=',cut), (forward(cut+length,n),'3010=',cut+length)):
                    anchors.append(dict(mapq=53,bp=3010,identity=3010/3011 if 'I' in cigar else 1.0,clip=0,clip_mode='exact',strand=strand,
                                        cigar=cigar,cut=c,target=[0,3010],query=q))
                a,b = forward(cut,cut+length)
                self.rows.append(dict(id=name, platform='ont', length=length, seq=seq, sha256=db.sha(seq),start=a,end=b,
                                      strand=strand,record_offset=out.tell(),molecule_sha256=db.sha(raw),molecule_length=n,anchors=anchors))
                self.local['ont',name] = raw
                out.write(f'>{name}\n{raw}\n'.encode())

    def set_baseline(self, extra='', prefix=17):
        left, right = self.wings
        text = 'T'*prefix + left + 'N'*11 + right
        # Wrap lines through probe words to exercise absolute coordinate recovery.
        self.baseline.write_text('>chr note\n' + '\n'.join(text[i:i+77] for i in range(0,len(text),77)) + '\n' + extra)

    def search(self):
        return SimpleNamespace(winner=None,status='terminal',families={},max_length=None)

    def standalone(self):
        search = self.search()
        with patch.object(db,'scan',return_value={'gap':self.rows}), patch.object(db,'_recruit_polishing_pointers',return_value={}):
            bridge = db.read_bridge(search,self.base,self.wings)
        return bridge[1] if bridge else search.diagnostic_bridge

    def test_two_sided_rescue_with_reverse_read_and_cigar(self):
        evidence = self.standalone()
        a = evidence['assessment']; proof = a['locus_proof']
        self.assertEqual((a['decision'],a['best_paired_mapq'],a['severe_dispersion']), ('pass',53,True))
        self.assertEqual(proof['baseline_sha256'], content_hash(self.baseline))
        # Even when fast_file_fingerprint uses stat-v1 (>=1 MiB baselines), locus_proof must emit true byte SHA-256!
        import FamilyTools
        with patch.object(FamilyTools, '_STAT_FINGERPRINT_MIN_BYTES', 1):
            self.assertNotEqual(FamilyTools.fast_file_fingerprint(self.baseline), content_hash(self.baseline))
            ev_big = self.standalone()
            self.assertEqual(ev_big['assessment']['locus_proof']['baseline_sha256'], content_hash(self.baseline))
        self.assertEqual((proof['policy'],proof['chromosome'],proof['gap_span0']), ('outer-probes-v1','chr',self.span))
        self.assertEqual([m['molecule_id'] for m in proof['molecules']], ['m0','m1'])
        for m in proof['molecules']:
            read = self.local['ont',m['molecule_id']]
            if m['molecule_id'] == 'm1':
                read = db.rc(read)
            self.assertEqual(m['molecule_sha256'],db.sha(read))
            for side,origin,wing in zip(m['sides'],(17,3038),self.wings):
                self.assertEqual(side['wing_interval0'],[origin,origin+len(wing)])
                hits = side['probes']
                self.assertGreaterEqual(len({p['word'] for p in hits}),3)
                self.assertGreaterEqual(hits[-1]['oriented_read_start0']-hits[0]['oriented_read_start0'],2000)
                for p in hits:
                    t = p['baseline_start0']-origin; q = p['oriented_read_start0']
                    self.assertEqual(p['word'],wing[t:t+31]); self.assertEqual(read[q:q+31],p['word'])
                    self.assertEqual(q, t + (int(t >= 800) if origin == 17 else 3031))

    def test_same_locus_reverse_copy_decoy_and_wrong_coordinates(self):
        left = self.wings[0]
        for extra,prefix in [(left+'\n',17), (db.rc(left)+'\n',17), ('>decoy\n'+left+'\n',17), ('',18)]:
            with self.subTest(prefix=prefix,extra=extra[:7]):
                self.set_baseline(extra,prefix)
                a = self.standalone()['assessment']
                self.assertEqual((a['decision'],a['locus_proof']['molecules']), ('diagnostic_only',[]))

    def test_one_verified_molecule_cannot_rescue(self):
        anchor = self.rows[1]['anchors'][0]
        for key,value in [('bp',2999),('mapq',49),('identity',.9499),('clip',101),('clip_mode','repeat_tail'),
                          ('cigar','800X1I2210X')]:
            with self.subTest(key=key), patch.dict(anchor,{key:value}):
                evidence = self.standalone()
                self.assertNotIn('delivered_insert_sha256',evidence)
                certified = evidence['assessment']['locus_proof']['molecules']
                self.assertEqual([m['molecule_id'] for m in certified],['m0'])

    def test_batched_preplanned_and_standalone_identical_and_cache_is_bound(self):
        # Two candidate jobs sharing a baseline, one census; final pass still projects each winner.
        standalone = self.standalone()
        other = self.root/'other'; other.mkdir()
        for p in (self.base.seqleft,self.base.seqright):
            (other/p.name).write_bytes(p.read_bytes())
        jobs = [dict(job_name=n,job_dir=d,chromosome='chr',gap_info=dict(start=3028,end=3038))
                for n,d in [('a',self.root),('b',other)]]
        with patch.object(db,'scan',return_value={n:self.rows for n in ('a','b')}), \
             patch.object(db,'_recruit_polishing_pointers',return_value={}), \
             patch('TandemTail.genomic_unique',wraps=genomic_unique) as census:
            db.batch_read_plan(jobs,self.root,500,None,1,self.root,baseline=self.baseline)
            self.assertEqual(census.call_count,1)
            self.base.read_bridge_plan=self.root/'read-bridge-plan.json'
            planned = db.read_bridge(self.search(),self.base,self.wings)[1]
            self.assertEqual(planned,standalone)
            self.assertEqual(census.call_count,1)
            with patch.object(self.base, 'tandem_baseline', None):
                search = self.search()
                self.assertIsNone(db.read_bridge(search,self.base,self.wings))
                self.assertIsNone(search.diagnostic_bridge['assessment']['locus_proof'])
            self.set_baseline('>new\nACGT\n')
            with self.assertRaisesRegex(ValueError,'census'):
                db.read_bridge(self.search(),self.base,self.wings)

    def test_family_gap_binds_locus_and_reuses_publication(self):
        import FamilyGap
        (self.root/'bridge-locus.json').write_text(json.dumps(dict(
            gap_span0=self.span, chromosome='chr', internal_islands=True, certify_locus=False)))
        self.base.MaximumExtensionRound = 0
        def compare(*args):
            return []
        compare.configure_boundaries = lambda *args: None
        compare.contract = {}
        context = dict(files={str(self.baseline): content_hash(self.baseline)}, code={}, tools={})
        del self.base.chromosome, self.base.gap_span0
        with patch('FamilyGap.MummerOverlap', return_value=compare), patch('FamilyGap.SingleRound'), \
             patch('FamilyGap.prepare_context', return_value=context), patch.object(db,'scan',return_value={'gap':self.rows}), \
             patch.object(db,'_recruit_polishing_pointers',return_value={}):
            out = FamilyGap.run_gap(self.base)
            self.assertEqual(out.status,'closed')
            self.assertEqual(out.result,load_result(self.root))
            a = out.result['bridge']['assessment']
            self.assertEqual(len(a['locus_proof']['molecules']),2)
            with patch.object(db, 'read_bridge', side_effect=AssertionError('must reuse manifest')):
                self.assertEqual(FamilyGap.run_gap(self.base).result,out.result)
                locus = self.root/'bridge-locus.json'
                locus.write_text(locus.read_text().replace('"chr"','"different"'))
                with self.assertRaisesRegex(ValueError,'changed'):
                    FamilyGap.run_gap(self.base)

    def test_no_census_for_ordinary_pass_but_island_and_explicit_certify(self):
        self.rows = self.rows[:2]
        with patch('TandemTail.genomic_unique', wraps=genomic_unique) as census:
            a = self.standalone()['assessment']
            self.assertEqual((a['decision'],a['locus_proof']), ('pass',None))
            census.assert_not_called()
            for field in ('internal_islands','certify_locus'):
                setattr(self.base, field, True)
                a = self.standalone()['assessment']
                self.assertEqual(len(a['locus_proof']['molecules']),2)
                delattr(self.base,field)
            self.assertEqual(census.call_count,2)


class PolishParalogGuardTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_cigar_identity_and_external_paralog_filter(self):
        from DirectBridge import (
            _paf_cigar_identity,
            _polish_read_passes_identity,
            _polished_passes_guard,
        )

        # 88% paralogous HiFi read must be rejected when external
        paralog_paf = [
            "m0", "3000", "0", "3000", "+", "bridge", "3000", "0", "3000",
            "2640", "3000", "60", "cg:Z:2640=360X",
        ]
        self.assertAlmostEqual(_paf_cigar_identity(paralog_paf), 0.88, places=4)
        self.assertFalse(_polish_read_passes_identity(paralog_paf, "hifi", "hifi", is_external=True))
        self.assertFalse(_polish_read_passes_identity(paralog_paf, "ont", "hifi", is_external=True))

        # 99.5% true HiFi read passes external filter
        true_hifi_paf = [
            "m1", "3000", "0", "3000", "+", "bridge", "3000", "0", "3000",
            "2985", "3000", "60", "cg:Z:2985=15X",
        ]
        self.assertTrue(_polish_read_passes_identity(true_hifi_paf, "hifi", "hifi", is_external=True))
        self.assertTrue(_polish_read_passes_identity(true_hifi_paf, "hifi", "hifi", is_external=False))

        # Guard rejects >10% length contraction on HiFi seed (e.g. Chr07 3062 -> 2502 bp)
        seed = ("ACGT" * 250)  # 1000 bp
        self.assertTrue(_polished_passes_guard(seed, seed, "hifi"))
        self.assertFalse(_polished_passes_guard(seed[:820], seed, "hifi"))
        self.assertTrue(_polished_passes_guard(seed[:880], seed, "ont"))

    def test_three_spanning_hifi_reads_exclude_external_paralogs(self):
        """With >=3 flank-anchored HiFi spanning reads, external local reads are never mixed in."""
        from DirectBridge import polish

        import random
        base = "".join(random.Random(42).choices("ACGT", k=1200))
        true_consensus = base[:600] + "ACG" + base[600:]
        seed = dict(seq=base, id="span1", length=len(base), platform="hifi")
        group = [
            seed,
            dict(seed, id="span2", seq=true_consensus),
            dict(seed, id="span3", seq=true_consensus),
        ]
        # 20 external paralogous reads with ~12% divergence
        flip = str.maketrans("ACGT", "TGCA")
        paralog = "".join(
            ch.translate(flip) if idx % 8 == 0 else ch for idx, ch in enumerate(base)
        )
        local = {("hifi", f"paralog_{i}"): paralog for i in range(20)}

        seen_query_counts = []
        seen_presets = []

        def fake_wave(tasks, threads, parallel=False):
            for name, ref_p, q_p, out_p, preset, extra in tasks:
                seen_presets.append(preset)
                q_seqs = list(fasta(q_p))
                if name == "directbridge.polish.screen":
                    seen_query_counts.append(len(q_seqs))
                lines = []
                for qn, qs in q_seqs:
                    lines.append(
                        f"{qn}\t{len(qs)}\t0\t{len(qs)}\t+\tbridge\t{len(base)}\t0\t{len(base)}\t"
                        f"{len(base)}\t{len(qs)}\t60\tcg:Z:600=3I600=\n"
                    )
                out_p.write_text("".join(lines))

        with patch("DirectBridge._run_minimap2_wave", side_effect=fake_wave), \
             patch("shutil.which", return_value=None):
            text, method = polish(seed, group, local, 1, self.root)

        self.assertEqual(seen_query_counts, [2])  # ONLY the 2 other spanning HiFi reads!
        self.assertEqual(seen_presets, ["map-hifi", "map-hifi"])
        self.assertEqual((text, method), (true_consensus, "anchored_poa"))

    def test_single_hifi_seed_rejects_divergent_external_paralogs(self):
        """With 1 spanning HiFi seed, divergent ~88% external reads are filtered out instead of corrupting seed."""
        from DirectBridge import polish

        import random
        base = "".join(random.Random(99).choices("ACGT", k=1000))
        seed = dict(seq=base, id="span1", length=len(base), platform="hifi")
        flip = str.maketrans("ACGT", "TGCA")
        paralog = "".join(
            ch.translate(flip) if idx % 8 == 0 else ch for idx, ch in enumerate(base)
        )
        local = {("hifi", f"paralog_{i}"): paralog for i in range(10)}

        def fake_wave(tasks, threads, parallel=False):
            for name, ref_p, q_p, out_p, preset, extra in tasks:
                q_seqs = list(fasta(q_p))
                lines = []
                for qn, qs in q_seqs:
                    # 880=120X -> 88% identity (must fail 98% external HiFi cutoff)
                    lines.append(
                        f"{qn}\t{len(qs)}\t0\t{len(qs)}\t+\tbridge\t{len(base)}\t0\t{len(base)}\t"
                        f"880\t1000\t60\tcg:Z:880=120X\n"
                    )
                out_p.write_text("".join(lines))

        with patch("DirectBridge._run_minimap2_wave", side_effect=fake_wave), \
             patch("shutil.which", return_value=None):
            text, method = polish(seed, [seed], local, 1, self.root)

        self.assertEqual((text, method), (base, "no_unique_polishing_alignments"))


if __name__ == "__main__":
    unittest.main()
