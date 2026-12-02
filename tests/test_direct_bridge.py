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


if __name__ == "__main__":
    unittest.main()
