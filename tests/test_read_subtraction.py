import copy
import gzip
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import DirectBridge as bridge
import ReadSubtraction as sub
from ExternalReads import validate
from ReadStore import FaiReadStore


class SubtractionTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.baseline = self.root / "draft.fa"
        self.baseline.write_text(">chr\n" + "C" * 800000 + "\n")
        self.parent = self.root / "normalized.fa"
        self.parent.write_text(
            ">keep-z description\nAAA\n>inside molecule\n" + "C" * 10000 + "\n>keep-a\nAT\n"
        )
        self.paf = self.root / "fixture.paf"
        self.paf.write_text(self.row())
        self.ctx = sub.context(self.baseline, self.paf)
        self.records = list(sub.paf(self.paf))
        self.seq = "C" * 10000

    def row(self, key="inside", lo=400000, dv="0.001", tp="P"):
        return f"{key}\t10000\t0\t10000\t+\tchr\t800000\t{lo}\t{lo + 10000}\t9990\t10000\t60\ttp:A:{tp}\ts1:i:1000\ts2:i:0\tdv:f:{dv}\n"

    def decision(self, records=None, seq=None, kind="hifi", motif=None, parts=1, ctx=None, seed=1000):
        ctx = ctx or self.ctx
        limits = sub.thresholds(kind, ctx, seed, 500, None, motif)
        return sub.is_safely_interior_explained(
            "inside", seq or self.seq, self.records if records is None else records, ctx, limits, parts
        )

    def test_each_predicate_and_boundaries(self):
        self.assertEqual(self.decision(), (True, "interior"))
        self.assertEqual(self.decision(kind="ont"), (True, "interior"))
        self.assertEqual(self.decision(parts=2), (False, "multipart_index_detected"))
        self.assertEqual(self.decision([]), (False, "unmapped"))
        self.assertFalse(self.decision(self.records * 2)[0])
        self.assertFalse(self.decision(seed=500000)[0])
        for changes, tags, reason in [
            ({"ql": 11000}, {}, "length_or_coordinates"),
            ({"qs": 201}, {}, "clipped"),
            ({"qe": 9799}, {}, "clipped"),
            ({"ts": 399949}, {}, "indel"),
            ({"mq": 59}, {}, "mapq"),
            ({"mq": 255}, {}, "mapq"),
            ({}, {"s1": 0}, "chain_competition"),
            ({}, {"s2": 850}, "chain_competition"),
            ({}, {"dv": 0.01}, "divergence"),
            ({}, {"dv": float("nan")}, "divergence"),
            ({"ts": 0, "te": 10000}, {}, "chromosome_end"),
            ({}, {"SA": "other"}, "split_or_ambiguous"),
        ]:
            r = copy.deepcopy(self.records[0])
            r.update(changes)
            r["tags"].update(tags)
            self.assertEqual(self.decision([r]), (False, reason))
        for tag in ("tp", "s1", "s2", "dv"):
            r = copy.deepcopy(self.records[0])
            del r["tags"][tag]
            self.assertFalse(self.decision([r])[0])
        sec = copy.deepcopy(self.records[0])
        sec["tags"].update(tp="S", s1=800)
        self.assertFalse(self.decision(self.records + [sec])[0])
        sec["tags"]["s1"] = 799
        self.assertTrue(self.decision(self.records + [sec])[0])
        self.assertFalse(self.decision(self.records + [sec] * 6)[0])
        for start in (0, 5000, 9940):
            seq = self.seq[:start] + "TTAGGG" * 10 + self.seq[start + 60 :]
            self.assertEqual(self.decision(seq=seq, motif="TTAGGG"), (False, "telomere_motif"))
        self.baseline.write_text(">chr\n" + "C" * 480000 + "N" + "C" * 319999 + "\n")
        self.assertEqual(self.decision(ctx=sub.context(self.baseline, self.paf)), (False, "gap"))

    def test_collapsed_depth_and_empirical_divergence(self):
        self.paf.write_text(
            "".join(self.row("q" + str(i), i * 10000) for i in range(80)) + self.row() + self.row()
        )
        ctx = sub.context(self.baseline, self.paf)
        self.assertEqual(ctx["summary"]["chr"]["median"], 1)
        self.assertEqual(self.decision(ctx=ctx), (False, "depth"))
        self.assertEqual(ctx["ont_dv"], 0.025)
        self.paf.write_text(self.row(dv=".018") * 100 + self.row(tp="S", dv=".08") * 200)
        ctx = sub.context(self.baseline, self.paf)
        self.assertEqual(ctx["ont_dv"], 0.018)
        self.assertTrue(ctx["protected"]["chr"][0])
        self.assertFalse(ctx["protected"]["chr"][40])
        self.baseline.write_text(">short\nACGT\n")
        self.paf.write_text("")
        self.assertTrue(sub.context(self.baseline, self.paf)["protected"]["short"][0])

    def mapper(self, parts):
        path = self.root / "minimap2"
        path.write_text(
            '#!/bin/sh\nif [ "$1" = --version ]; then echo fixture; exit 0; fi\n'
            + 'echo "[M::main] loaded/built the index for 1 target sequence(s)" >&2\n' * parts
            + f'cat "{self.paf}"\n'
        )
        path.chmod(0o755)
        return patch.dict(os.environ, PATH=str(self.root) + os.pathsep + os.environ["PATH"])

    def test_modes_receipt_index_gate_and_manifest_integrity(self):
        self.assertEqual(sub.run(self.parent, None, "hifi", self.root / "off"), self.parent)
        self.assertFalse((self.root / "off").exists())
        for mode, parts in [("shadow", 1), ("auto", 1), ("auto", 2), ("auto", 0)]:
            dest = self.root / (mode + str(parts))
            with self.mapper(parts):
                out = Path(sub.run(self.parent, self.baseline, "hifi", dest, mode=mode))
            receipt = dest / "read-subtraction.json"
            data = json.loads(receipt.read_text())
            self.assertEqual(data["index_parts"], parts)
            self.assertNotIn("-c", data["minimap2"]["argv"])
            self.assertEqual(data["fail_closed_reason"], None if parts == 1 else "multipart_index_detected")
            self.assertEqual(data["counts"]["subtracted"], int(parts == 1))
            self.assertEqual(
                gzip.open(dest / "subtracted_ids.txt.gz", "rt").read(), "inside\n" if parts == 1 else ""
            )
            if mode == "shadow":
                self.assertEqual(out, self.parent)
                self.assertEqual(len(list(dest.glob("filtered*"))), 0)
            else:
                with FaiReadStore(out) as store:
                    self.assertEqual(
                        list(store), ["keep-z", "keep-a"] if parts == 1 else ["keep-z", "inside", "keep-a"]
                    )
                    self.assertEqual(store["keep-z"].description, "keep-z description")
                self.assertEqual(
                    validate(
                        "hifi", [self.parent], out, None, self.root / "job", receipt, baseline=self.baseline
                    )["path"],
                    str(out),
                )
                with self.assertRaises(ValueError):
                    validate(
                        "hifi", [self.parent], out, None, self.root / "job", receipt, baseline=self.parent
                    )
                with self.assertRaises(ValueError):
                    validate(
                        "hifi", [self.baseline], out, None, self.root / "job", receipt, baseline=self.baseline
                    )
                out.write_bytes(out.read_bytes().replace(b"AAA", b"TTT"))
                with self.assertRaises(ValueError):
                    validate("hifi", None, out, None, self.root / "job", receipt, baseline=self.baseline)

    @unittest.skipUnless(shutil.which("seqkit"), "requires seqkit to generate the parent stats")
    def test_preprocessor_pins_parent_stats_and_revalidates_resume(self):
        from AutoGapfillerPart1 import ReadsPreprocessor

        ref = ReadsPreprocessor(self.root / "ref")
        exp = ReadsPreprocessor(self.root / "exp")
        ref.process(prepared_hifi_fasta=self.parent, routing={"kmer_filter": False})
        opts = dict(read_subtraction="auto", kmer_mode="auto", baseline=str(self.baseline))
        with self.mapper(1):
            result = exp.process(prepared_hifi_fasta=self.parent, routing=opts)
        self.assertEqual(
            (ref.output_dir / "HiFi.reads.stat").read_bytes(),
            (exp.output_dir / "HiFi.reads.stat").read_bytes(),
        )
        self.assertEqual(result["hifi_stats"]["MaxLength"], 10000)
        self.assertEqual(result["hifi_stats"]["Number"], 3)
        self.assertFalse((exp.output_dir / "hifi_reads_part").exists())
        self.assertFalse(list(exp.output_dir.glob("*.idx")))
        filtered = Path(result["hifi_fasta"])
        self.assertNotIn(">inside", filtered.read_text())
        self.assertTrue(exp.process(prepared_hifi_fasta=self.parent, routing=opts)["skipped"])
        filtered.write_text(filtered.read_text().replace("AAA", "TTT"))
        with self.assertRaises(ValueError):
            exp.process(prepared_hifi_fasta=self.parent, routing=opts)

    @unittest.skipUnless(shutil.which("minimap2"), "requires native minimap2")
    def test_native_single_part_chaining_without_dp(self):
        import random

        genome = "".join(random.Random(42).choices("ACGT", k=320000))
        self.baseline.write_text(">chr\n" + genome + "\n")
        self.parent.write_text(
            ">internal\n" + genome[150000:160000] + "\n>near_end\n" + genome[:10000] + "\n"
        )
        dest = self.root / "native"
        sub.run(self.parent, self.baseline, "hifi", dest, mode="shadow")
        receipt = json.loads((dest / "read-subtraction.json").read_text())
        self.assertEqual(receipt["index_parts"], 1)
        self.assertEqual(gzip.open(dest / "subtracted_ids.txt.gz", "rt").read(), "internal\n")
        self.assertEqual(receipt["counts"]["retention_reasons"], {"chromosome_end": 1})

    @unittest.skipUnless(shutil.which("seqkit"), "requires seqkit")
    def test_standalone_cli_routes_with_no_parts_and_retains_raw_quality_binding(self):
        import runpy
        import TelSeeker

        root = self.root / "standalone"
        raw = self.root / "source.fastq"
        from Bio import SeqIO

        raw.write_text(
            "".join(
                "@" + r.description + "\n" + str(r.seq) + "\n+\n" + "I" * len(r) + "\n"
                for r in SeqIO.parse(self.parent, "fasta")
            )
        )
        argv = [
            "DEGAP.py",
            "--mode",
            "telseeker",
            "--genome",
            str(self.baseline),
            "--motif",
            "TTAGGG",
            "--target_ends",
            "chr.R",
            "--prepared-ont-fasta",
            str(self.parent),
            "--ont",
            str(raw),
            "--read-subtraction",
            "auto",
            "--kmer-mode",
            "auto",
            "--remove",
            "3",
            "-t",
            "1",
            "-o",
            str(root),
        ]
        with (
            self.mapper(1),
            patch.object(sys, "argv", argv),
            patch.object(TelSeeker.TelSeeker, "run", autospec=True) as call,
        ):
            runpy.run_path(str(Path(sub.__file__).with_name("DEGAP.py")))
        runner = call.call_args.args[0]
        self.assertFalse(runner.kmer_filter)
        self.assertFalse((root / "ont_reads_part").exists())
        self.assertEqual(Path(runner.readsDict).name, "filtered_ont.fa")
        self.assertEqual(runner.original_reads_info["original_ont"], str(raw))
        self.assertEqual(runner.maxReadsLen, 10000)
        with FaiReadStore(runner.readsDict) as f:
            self.assertEqual(list(f), ["keep-z", "keep-a"])

    def test_bridge_binds_actual_pool_and_separate_polishing_offsets(self):
        dest = self.root / "auto"
        with self.mapper(1):
            out = Path(sub.run(self.parent, self.baseline, "hifi", dest, mode="auto"))
        job = self.root / "job"
        job.mkdir()
        for side in ("left", "right"):
            (job / ("seq" + side + ".fasta")).write_text(">s\n" + self.seq + "\n")
        with patch.object(bridge, "_recruit_polishing_pointers", return_value={}) as recruit:
            bridge.batch_read_plan(
                [dict(job_name="gap", job_dir=str(job))],
                self.root,
                500,
                None,
                1,
                self.root,
                skip_gaps=["gap"],
                pools=[("hifi", out)],
                polishing_pools=[("hifi", self.parent)],
            )
        plan = json.loads((job / "read-bridge-plan.json").read_text())
        self.assertEqual(recruit.call_args.args[0], [("hifi", self.parent)])
        meta = plan["pools"]["hifi"]
        self.assertEqual(
            meta["receipt_sha256"]["read-subtraction.json"], sub.content_hash(dest / "read-subtraction.json")
        )
        self.assertEqual(plan["polishing_pools"]["hifi"]["binding"]["sha256"], sub.content_hash(self.parent))
        (dest / "read-subtraction.json").write_text("{}")
        with self.assertRaises(ValueError):
            bridge._verify_pool(out, meta)
        meta = bridge._pool_binding(out)
        out.write_text(out.read_text().replace("AAA", "TTT"))
        with self.assertRaises(ValueError):
            bridge._verify_pool(out, meta)

    def test_equal_size_rewrite_with_restored_mtime_invalidates_cached_digest(self):
        # Exercise the large-file SHA memoization branch without allocating a large file.
        with patch("FamilyTools._STAT_FINGERPRINT_MIN_BYTES", 1):
            binding = bridge._pool_binding(self.parent)
            stamp = self.parent.stat()
            self.parent.write_bytes(self.parent.read_bytes().replace(b"AAA", b"GGG"))
            os.utime(self.parent, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
            with self.assertRaises(ValueError):
                bridge._verify_pool(self.parent, binding)

    @unittest.skipUnless(shutil.which("seqkit"), "requires native seqkit split")
    def test_auto_large_policy_shards_bind_to_residual_not_parent(self):
        from AutoGapfillerPart1 import ReadsPreprocessor

        pre = ReadsPreprocessor(self.root / "split")
        opts = dict(
            read_subtraction="auto", kmer_mode="auto", kmer_auto_max_gb=0, baseline=str(self.baseline)
        )
        with self.mapper(1):
            result = pre.process(prepared_hifi_fasta=self.parent, routing=opts)
        parts = pre.output_dir / "hifi_reads_part"
        sub.verify_parts(result["hifi_fasta"], parts)
        (shard,) = parts.glob("*.fa*")
        self.assertNotIn(">inside", shard.read_text())
        shard.write_text(shard.read_text().replace("AAA", "GGG"))
        with self.assertRaisesRegex(ValueError, "parts"):
            pre.process(prepared_hifi_fasta=self.parent, routing=opts)
