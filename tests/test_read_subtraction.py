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

    def mapper(self, parts=1, *, stderr=None, paf_path=None):
        path = self.root / "minimap2"
        paf_file = paf_path or self.paf
        if stderr is None:
            lengths, _ = sub.targets(self.baseline)
            n_seq = len(lengths)
            total_bp = sum(lengths.values())
            block = (
                f'echo "[M::main] loaded/built the index for {n_seq} target sequence(s)" >&2\n'
                f'echo "[M::mm_idx_stat] kmer size: 19; skip: 19; is_hpc: 0; #seq: {n_seq}" >&2\n'
                f'echo "[M::mm_idx_stat::0.001*1.00] distinct minimizers: 10 (0.00% are singletons); '
                f'average occurrences: 1.000; average spacing: 10.000; total length: {total_bp}" >&2\n'
            )
            stderr_script = block * parts
        else:
            err_file = self.root / "fake_minimap2.stderr"
            err_file.write_text(stderr)
            stderr_script = f'cat "{err_file}" >&2\n'
        path.write_text(
            '#!/bin/sh\nif [ "$1" = --version ]; then echo fixture; exit 0; fi\n'
            + stderr_script
            + f'cat "{paf_file}"\n'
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

    def test_strict_single_part_diagnostics_and_inventory_verification(self):
        # Synthetic two-load stderr where second omits "the" + one matching idx_stat header.
        two_loads_no_the = (
            "[M::main] loaded/built the index for 1 target sequence(s)\n"
            "[M::mm_idx_stat] kmer size: 19; skip: 19; is_hpc: 0; #seq: 1\n"
            "[M::mm_idx_stat::0.001*1.00] distinct minimizers: 10; total length: 800000\n"
            "[M::main] loaded/built index for 1 target sequence(s)\n"
        )
        cases = [
            ("two_loads_omits_the", two_loads_no_the, 2, "multipart_index_detected"),
            (
                "mismatched_bp",
                "[M::main] loaded/built the index for 1 target sequence(s)\n"
                "[M::mm_idx_stat] kmer size: 19; skip: 19; is_hpc: 0; #seq: 1\n"
                "[M::mm_idx_stat::0.001*1.00] distinct minimizers: 10; total length: 799999\n",
                1,
                "index_inventory_mismatch",
            ),
            (
                "mismatched_seq_count",
                "[M::main] loaded/built the index for 2 target sequence(s)\n"
                "[M::mm_idx_stat] kmer size: 19; skip: 19; is_hpc: 0; #seq: 2\n"
                "[M::mm_idx_stat::0.001*1.00] distinct minimizers: 10; total length: 800000\n",
                1,
                "index_inventory_mismatch",
            ),
            (
                "missing_idx_stat",
                "[M::main] loaded/built the index for 1 target sequence(s)\n",
                1,
                "index_inventory_mismatch",
            ),
        ]
        for label, stderr_text, want_parts, want_reason in cases:
            with self.subTest(label=label):
                dest = self.root / ("diag_" + label)
                with self.mapper(stderr=stderr_text):
                    out = Path(sub.run(self.parent, self.baseline, "hifi", dest, mode="auto"))
                data = json.loads((dest / "read-subtraction.json").read_text())
                self.assertEqual(data["index_parts"], want_parts)
                self.assertEqual(data["fail_closed_reason"], want_reason)
                self.assertEqual(data["counts"]["subtracted"], 0)
                with FaiReadStore(out) as store:
                    self.assertEqual(list(store), ["keep-z", "inside", "keep-a"])

    def test_strict_paf_tag_types_and_finite_scores(self):
        bad_rows = [
            ("tp_wrong_type", self.row().replace("tp:A:P", "tp:Z:P")),
            ("s1_float_type", self.row().replace("s1:i:1000", "s1:f:1000")),
            ("s1_inf", self.row().replace("s1:i:1000", "s1:f:inf")),
            ("s1_non_int", self.row().replace("s1:i:1000", "s1:i:1000.5")),
            ("s2_float_type", self.row().replace("s2:i:0", "s2:f:0.0")),
            ("dv_inf", self.row(dv="inf")),
            ("dv_nan", self.row(dv="nan")),
            ("dv_wrong_type", self.row().replace("dv:f:0.001", "dv:Z:0.001")),
            ("cm_wrong_type", self.row().rstrip("\n") + "\tcm:Z:10\n"),
            ("rl_wrong_type", self.row().rstrip("\n") + "\trl:f:10.0\n"),
        ]
        for label, text in bad_rows:
            with self.subTest(label=label):
                paf_file = self.root / f"bad_{label}.paf"
                paf_file.write_text(text)
                recs = list(sub.paf(paf_file))
                self.assertFalse(self.decision(records=recs)[0])
                dest = self.root / f"bad_run_{label}"
                with self.mapper(1, paf_path=paf_file):
                    sub.run(self.parent, self.baseline, "hifi", dest, mode="auto")
                data = json.loads((dest / "read-subtraction.json").read_text())
                self.assertEqual(data["counts"]["subtracted"], 0)

    def test_arbitrary_interleaved_paf_order_and_bounded_memory_secondaries(self):
        parent = self.root / "interleaved_parent.fa"
        parent.write_text(
            ">keep_a\n" + "C" * 10000 + "\n>drop_b\n" + "C" * 10000 + "\n>keep_unmapped\nACG\n"
        )
        a_prim = self.row("keep_a", lo=350000, tp="P")
        a_sec = self.row("keep_a", lo=450000, tp="S").replace("s1:i:1000", "s1:i:850")
        b_prim = self.row("drop_b", lo=400000, tp="P")
        contiguous = self.root / "contiguous.paf"
        contiguous.write_text(a_prim + a_sec + b_prim)
        interleaved = self.root / "interleaved.paf"
        interleaved.write_text(a_prim + b_prim + a_sec)
        reversed_interleaved = self.root / "reversed_interleaved.paf"
        reversed_interleaved.write_text(a_sec + b_prim + a_prim)

        receipts = {}
        pools = {}
        for name, paf_file in [
            ("contiguous", contiguous),
            ("interleaved", interleaved),
            ("reversed_interleaved", reversed_interleaved),
        ]:
            dest = self.root / ("order_" + name)
            with self.mapper(1, paf_path=paf_file):
                out = Path(sub.run(parent, self.baseline, "hifi", dest, mode="auto"))
            receipts[name] = json.loads((dest / "read-subtraction.json").read_text())["counts"]
            pools[name] = out.read_text()
        self.assertEqual(receipts["interleaved"], receipts["contiguous"])
        self.assertEqual(receipts["reversed_interleaved"], receipts["contiguous"])
        self.assertEqual(pools["interleaved"], pools["contiguous"])
        self.assertEqual(pools["reversed_interleaved"], pools["contiguous"])
        self.assertEqual(receipts["interleaved"]["subtracted"], 1)
        self.assertEqual(receipts["interleaved"]["retention_reasons"], {"chain_competition": 1, "unmapped": 1})

        # Anomalous read with 10,000 interleaved secondary hits stays O(1) per read.
        many_sec = self.root / "many_sec.paf"
        low_sec = self.row("keep_a", lo=450000, tp="S").replace("s1:i:1000", "s1:i:100")
        with many_sec.open("w") as handle:
            handle.write(a_prim)
            for _ in range(5000):
                handle.write(low_sec)
            handle.write(b_prim)
            for _ in range(5000):
                handle.write(low_sec)
        ctx = sub.context(self.baseline, many_sec)
        lim = sub.thresholds("hifi", ctx, 1000, 500, None, None)
        acc = sub.PAFAccumulator({"keep_a": 10000, "drop_b": 10000, "keep_unmapped": 3}, ctx, lim)
        for rec in sub.paf(many_sec):
            acc.add(rec)
        self.assertEqual(len(acc._sec_count), 3)
        self.assertLessEqual(acc._sec_count[0], lim["max_secondaries"] + 1)
        self.assertEqual(acc.verdict("keep_a", "C" * 10000), (False, "split_or_ambiguous"))
        self.assertEqual(acc.verdict("drop_b", "C" * 10000), (True, "interior"))
        self.assertEqual(acc.verdict("keep_unmapped", "ACG"), (False, "unmapped"))

    @unittest.skipUnless(shutil.which("seqkit"), "requires seqkit")
    def test_preseeded_bogus_stats_recomputed_and_pinned_to_full_parent(self):
        from AutoGapfillerPart1 import ReadsPreprocessor

        exp = ReadsPreprocessor(self.root / "bogus_stat")
        (exp.output_dir / "HiFi.reads.stat").write_text("Number\t1\nTolalLenth\t2\nMaxLength\t2\nSeedLength\t1\n")
        opts = dict(read_subtraction="auto", kmer_mode="auto", baseline=str(self.baseline))
        with self.mapper(1):
            result = exp.process(prepared_hifi_fasta=self.parent, routing=opts)
        self.assertEqual(result["hifi_stats"]["MaxLength"], 10000)
        self.assertEqual(result["hifi_stats"]["SeedLength"], 20000)
        self.assertEqual(result["hifi_stats"]["Number"], 3)
        receipt = json.loads((exp.output_dir / "read-subtraction/hifi/read-subtraction.json").read_text())
        self.assertEqual(receipt["options"]["seed_len"], 20000)
        # Tampering with saved stats after publication must fail resume.
        (exp.output_dir / "HiFi.reads.stat").write_text("Number\t1\nTolalLenth\t2\nMaxLength\t2\nSeedLength\t1\n")
        with self.assertRaisesRegex(ValueError, "mismatch"):
            exp.process(prepared_hifi_fasta=self.parent, routing=opts)

    @unittest.skipUnless(shutil.which("seqkit"), "requires seqkit")
    def test_standalone_degap_recomputes_preseeded_bogus_stats(self):
        import runpy
        import TelSeeker

        root = self.root / "degap_bogus"
        root.mkdir()
        (root / "ONT.reads.stat").write_text("Number\t1\nTolalLenth\t2\nMaxLength\t2\nSeedLength\t1\n")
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
        self.assertEqual(runner.maxReadsLen, 10000)
        receipt = json.loads((root / "read-subtraction/ont/read-subtraction.json").read_text())
        self.assertEqual(receipt["options"]["seed_len"], 20000)

    @unittest.skipUnless(shutil.which("seqkit"), "requires native seqkit split")
    def test_resume_rejects_deleted_required_reads_part(self):
        from AutoGapfillerPart1 import ReadsPreprocessor

        pre = ReadsPreprocessor(self.root / "resume_parts")
        opts = dict(
            read_subtraction="auto", kmer_mode="auto", kmer_auto_max_gb=0, baseline=str(self.baseline)
        )
        with self.mapper(1):
            pre.process(prepared_hifi_fasta=self.parent, routing=opts)
        parts = pre.output_dir / "hifi_reads_part"
        self.assertTrue(any(parts.glob("*.fa*")))
        shutil.rmtree(parts)
        with self.assertRaisesRegex(ValueError, "Missing or empty required hifi reads parts"):
            pre.process(prepared_hifi_fasta=self.parent, routing=opts)
        parts.mkdir()
        with self.assertRaisesRegex(ValueError, "Missing or empty required hifi reads parts"):
            pre.process(prepared_hifi_fasta=self.parent, routing=opts)

    @unittest.skipUnless(shutil.which("seqkit"), "requires seqkit")
    def test_legacy_depth_filter_resume_pins_filtered_stats_source_and_rejects_tampering(self):
        from AutoGapfillerPart1 import ReadsPreprocessor

        raw = self.root / "four_reads.fa"
        raw.write_text(">r1\nACGT\n>r2\n" + "C" * 500 + "\n>r3\n" + "G" * 1000 + "\n>r4\nTTTT\n")
        filtered = self.root / "Genome.inputCtg.usefullReads.fa"
        filtered.write_text(">r1\nACGT\n>r2\n" + "C" * 500 + "\n")
        out_dir = self.root / "legacy_depth"

        pre = ReadsPreprocessor(out_dir, filterDepthHifi=3.0)
        with patch.object(pre, "_apply_depth_filter", return_value=(filtered, None)):
            first = pre.process(hifi_reads=[str(raw)], routing={"kmer_filter": False})
        self.assertEqual(first["hifi_stats"]["Number"], 2)
        self.assertEqual(first["hifi_stats"]["MaxLength"], 500)
        cfg = json.loads((pre.output_dir / "preprocessing_config.json").read_text())
        self.assertEqual(cfg["stats_sources"]["hifi"]["path"], str(filtered.resolve()))

        # Resume with legacy filterDepthHifi must succeed (skipped=True) against the depth-filtered source.
        resumed = ReadsPreprocessor(out_dir, filterDepthHifi=3.0).process(
            hifi_reads=[str(raw)], routing={"kmer_filter": False}
        )
        self.assertTrue(resumed["skipped"])
        self.assertEqual(resumed["hifi_stats"]["Number"], 2)

        # Tampering with HiFi.reads.stat must fail closed on resume.
        stat_path = pre.output_dir / "HiFi.reads.stat"
        saved_stat = stat_path.read_text()
        stat_path.write_text("Number\t1\nTolalLenth\t2\nMaxLength\t2\nSeedLength\t1\n")
        with self.assertRaisesRegex(ValueError, "mismatch"):
            ReadsPreprocessor(out_dir, filterDepthHifi=3.0).process(
                hifi_reads=[str(raw)], routing={"kmer_filter": False}
            )

        # Restoring stat and mutating the depth-filtered source must also fail closed on resume.
        stat_path.write_text(saved_stat)
        filtered.write_text("".join([">r1\nTTTT\n>r2\n", "A" * 500, "\n"]))
        with self.assertRaisesRegex(ValueError, "missing or changed"):
            ReadsPreprocessor(out_dir, filterDepthHifi=3.0).process(
                hifi_reads=[str(raw)], routing={"kmer_filter": False}
            )

    @unittest.skipUnless(shutil.which("seqkit"), "requires seqkit")
    def test_pre_subtracted_external_manifest_preserves_parent_stats_and_polishing_in_children(self):
        import runpy
        import AutoGapfillerPart1
        import AutoGapfillerPart3
        import DirectBridge
        import GapFiller

        # Produce a real pre-subtracted residual pool + read-subtraction.json where the longest
        # read (10,000 bp) is subtracted and only shorter reads remain in filtered_hifi.fa.
        parent = self.root / "full_parent_b1.fa"
        parent.write_text(">drop_long\n" + "A" * 10000 + "\n>keep_short\n" + "C" * 400 + "\n")
        paf_file = self.root / "b1.paf"
        paf_file.write_text(self.row("drop_long", lo=400000, tp="P"))
        sub_dir = self.root / "pre_sub"
        with self.mapper(1, paf_path=paf_file):
            filtered = Path(sub.run(parent, self.baseline, "hifi", sub_dir, mode="auto"))
        manifest = sub_dir / "read-subtraction.json"
        self.assertTrue(manifest.is_file())

        work = self.root / "cgat_pre_sub_run"
        pre = AutoGapfillerPart1.ReadsPreprocessor(work)
        pre.process(
            prepared_hifi_fasta=str(filtered),
            prepared_hifi_manifest=str(manifest),
            routing={"kmer_filter": False, "read_subtraction": "off", "baseline": str(self.baseline)},
        )
        stat_path = pre.output_dir / "HiFi.reads.stat"
        orig_stat = stat_path.read_text()
        self.assertIn("MaxLength\t10000", orig_stat)

        # AutoGapfillerPart2 + AutoGapfillerPart3 must pass pools=[filtered] and polishing_pools=[full_parent].
        import AutoGapfillerPart2
        gap_genome = self.root / "gap_genome_b1.fa"
        gap_genome.write_text(">chr1\n" + "A" * 500 + "N" * 50 + "C" * 500 + "\n")
        AutoGapfillerPart2.GapDetector(str(gap_genome), str(work)).detect()
        mgr = AutoGapfillerPart3.JobManager(
            work,
            degap_params={
                "hifi": [str(filtered)],
                "kmer_filter": False,
                "read_subtraction": "off",
                "thread": 1,
                "edge": 500,
                "MaximumExtensionLength": 5000,
                "MaximumExtensionRound": 1,
            },
        )
        captured = {}
        def fake_batch_read_plan(*args, **kwargs):
            captured.update(kwargs)
        with patch.object(DirectBridge, "batch_read_plan", side_effect=fake_batch_read_plan):
            mgr.setup_jobs()
        self.assertEqual(len(captured.get("pools") or ()), 1)
        self.assertEqual(Path(captured["pools"][0][1]).resolve(), filtered.resolve())
        self.assertEqual(Path(captured["polishing_pools"][0][1]).resolve(), parent.resolve())

        # Child DEGAP.py (no --prepared-* args) must inherit full parent stats and NEVER clobber symlinked stat!
        job_dir = Path(mgr.job_dirs[0]["job_dir"])
        child_argv = [
            "DEGAP.py", "--mode", "gapfiller", "--hifi", str(filtered),
            "--seqleft", str(job_dir / "seqleft.fasta"),
            "--seqright", str(job_dir / "seqright.fasta"),
            "--no-kmer-filter", "--read-subtraction", "off",
            "--MaximumExtensionRound", "0", "--remove", "3", "-t", "1", "-o", str(job_dir),
        ]
        with patch.object(sys, "argv", child_argv), patch.object(GapFiller, "GapFiller", autospec=True):
            runpy.run_path(str(Path(sub.__file__).with_name("DEGAP.py")))
        self.assertEqual(stat_path.read_text(), orig_stat)

        # Resume must still succeed cleanly after child ran!
        resumed = AutoGapfillerPart1.ReadsPreprocessor(work).process(
            prepared_hifi_fasta=str(filtered),
            prepared_hifi_manifest=str(manifest),
            routing={"kmer_filter": False, "read_subtraction": "off", "baseline": str(self.baseline)},
        )
        self.assertTrue(resumed["skipped"])

    def test_parallel_telomere_motif_scan_matches_serial_and_regex_exactly(self):
        import random
        from ReadStore import FaiReadStore, iter_fasta_range
        from TelSeekerPart1 import _strand_patterns, _exact_units, classify_read_by_terminal_telomere

        rng = random.Random(2026)
        fa = self.root / "motif_parity.fa"
        seqs = []
        with fa.open("w") as out:
            for i in range(60):
                s = "".join(rng.choices("ACGT", k=3000))
                if i == 5:
                    s = "TTTAGGG" * 70 + s[490:]
                elif i == 12:
                    s = s[:1200] + "CCCTAAACCCTAAA" + s[1214:]
                elif i == 23:
                    s = s[:800] + "TTTAGGG" + "ACGT" + "TTTAGGG" + s[818:]
                elif i == 31:
                    s = s[:1500] + "GGTTTAG" + "A" * 7 + "GTTTAGG" + s[1521:]
                elif i == 44:
                    # Separated by 8 > 7 bp: must NOT trigger interstitial motif unless another pair exists
                    s = "A" * 1000 + "TTTAGGG" + "C" * 8 + "TTTAGGG" + "A" * 1000
                seqs.append(s)
                out.write(f">r{i}\n{s}\n")

        limits = dict(motif="TTTAGGG", tel_n=100, tel_r=0.6, tel_mm=0)
        strands = _strand_patterns("TTTAGGG")
        def legacy_has_motif(seq):
            if classify_read_by_terminal_telomere(seq, "TTTAGGG", 100, 0.6, 0)["passed"]:
                return True
            upper = seq.upper()
            for pats in strands:
                prev = -len(seq) - 8
                for hit in _exact_units(pats, 7).finditer(upper):
                    if hit.start() - prev <= 7:
                        return True
                    prev = hit.end()
            return False

        for i, s in enumerate(seqs):
            self.assertEqual(sub._has_telomere_motif(s, limits), legacy_has_motif(s), f"read {i}")

        mask = bytearray([1] * len(seqs))
        mask[5] = 0  # skipped by PAF mask
        with FaiReadStore(fa, directory=self.root) as store:
            serial = {
                i for i, (_, _, s) in enumerate(iter_fasta_range(fa, 0, fa.stat().st_size))
                if mask[i] and sub._has_telomere_motif(s, limits)
            }
            parallel = sub._scan_telomere_motifs_parallel(fa, store, mask, limits, threads=4)
        self.assertEqual(parallel, serial)
        self.assertIn(12, parallel)
        self.assertIn(23, parallel)
        self.assertIn(31, parallel)
        self.assertNotIn(5, parallel)
        self.assertNotIn(44, parallel)

    def test_minimap_filter_and_mid_occ_bounds_passthrough_and_validation(self):
        dest_ont = self.root / "ont_f"
        with self.mapper(1):
            sub.run(self.parent, self.baseline, "ont", dest_ont, mode="shadow", minimap_filter="0.005")
        rec_ont = json.loads((dest_ont / "read-subtraction.json").read_text())
        argv_ont = rec_ont["minimap2"]["argv"]
        self.assertEqual(argv_ont[argv_ont.index("-f") + 1], "0.005")
        self.assertEqual(argv_ont[argv_ont.index("-U") + 1], "50,500")
        self.assertEqual(rec_ont["options"]["minimap_filter"], "0.005")
        self.assertEqual(rec_ont["options"]["mid_occ_bounds"], [50, 500])

        dest_hifi = self.root / "hifi_f"
        with self.mapper(1):
            sub.run(self.parent, self.baseline, "hifi", dest_hifi, mode="shadow", minimap_filter="0.005")
        rec_hifi = json.loads((dest_hifi / "read-subtraction.json").read_text())
        argv_hifi = rec_hifi["minimap2"]["argv"]
        self.assertEqual(argv_hifi[argv_hifi.index("-f") + 1], "0.005")
        self.assertNotIn("-U", argv_hifi)
        self.assertNotIn("mid_occ_bounds", rec_hifi["options"])

        dest_custom = self.root / "ont_custom"
        with self.mapper(1):
            sub.run(
                self.parent,
                self.baseline,
                "ont",
                dest_custom,
                mode="shadow",
                minimap_filter="0.005",
                min_mid_occ=80,
                max_mid_occ=600,
                score_ratio=0.70,
            )
        rec_custom = json.loads((dest_custom / "read-subtraction.json").read_text())
        argv_custom = rec_custom["minimap2"]["argv"]
        self.assertEqual(argv_custom[argv_custom.index("-U") + 1], "80,600")
        self.assertEqual(rec_custom["thresholds"]["score_ratio"], 0.70)
        self.assertEqual(rec_custom["options"]["score_ratio"], 0.70)
        with self.assertRaises(ValueError):
            sub.run(self.parent, self.baseline, "ont", dest_custom, mode="shadow", minimap_filter="0.005")

        for bad in ("-0.005", "--foo", "0", "nan", "abc"):
            with self.assertRaises(ValueError):
                sub.run(self.parent, self.baseline, "ont", self.root / "bad_f", mode="shadow", minimap_filter=bad)
        with self.assertRaises(ValueError):
            sub.run(
                self.parent,
                self.baseline,
                "ont",
                self.root / "bad_u",
                mode="shadow",
                min_mid_occ=600,
                max_mid_occ=50,
            )

    def test_terminal_safe_predicate_and_inline_fai_parity(self):
        from FamilyTools import content_hash

        reads_fa = self.root / "ts_reads.fa"
        seqs = {
            "interior_clean": "C" * 10000,
            "clipped_high_mq": "C" * 10000,
            "clipped_low_mq": "C" * 10000,
            "sec_near_end": "C" * 10000,
            "prim_near_end": "C" * 10000,
            "unmapped_r": "A" * 5000,
            "chain_comp": "C" * 10000,
        }
        # Mix wrapped and single-line records to exercise both fast and wrapped write paths.
        with reads_fa.open("w") as out:
            for k, v in seqs.items():
                if k == "clipped_high_mq":
                    out.write(f">{k} wrapped desc\n" + "\n".join(v[i : i + 100] for i in range(0, len(v), 100)) + "\n")
                else:
                    out.write(f">{k} desc\n{v}\n")

        paf_file = self.root / "ts.paf"
        paf_file.write_text(
            "".join(
                [
                    # 1. Clean interior -> subtracted & NOT terminal_safe
                    "interior_clean\t10000\t0\t10000\t+\tchr\t800000\t400000\t410000\t9990\t10000\t60\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n",
                    # 2. Clipped interior, MAPQ=60, no competition -> retained in filtered, NOT terminal_safe
                    "clipped_high_mq\t10000\t1500\t10000\t+\tchr\t800000\t400000\t408500\t8490\t8500\t60\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n",
                    # 3. Clipped interior AND MAPQ=0 -> MUST BE terminal_safe (tests _FLAG_LOW_MAPQ_OR_CHAIN)
                    "clipped_low_mq\t10000\t1500\t10000\t+\tchr\t800000\t400000\t408500\t8490\t8500\t0\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n",
                    # 4. Clean interior primary + low-score secondary within 200kb of end -> MUST BE terminal_safe
                    "sec_near_end\t10000\t0\t10000\t+\tchr\t800000\t400000\t410000\t9990\t10000\t60\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n",
                    "sec_near_end\t10000\t0\t10000\t+\tchr\t800000\t40000\t50000\t9000\t10000\t0\ttp:A:S\ts1:i:200\n",
                    # 5. Primary within 200kb of end -> MUST BE terminal_safe
                    "prim_near_end\t10000\t0\t10000\t+\tchr\t800000\t50000\t60000\t9990\t10000\t60\ttp:A:P\ts1:i:1000\ts2:i:0\tdv:f:0.001\n",
                    # 6. Chain competition interior -> MUST BE terminal_safe
                    "chain_comp\t10000\t0\t10000\t+\tchr\t800000\t400000\t410000\t9990\t10000\t60\ttp:A:P\ts1:i:1000\ts2:i:850\tdv:f:0.001\n",
                ]
            )
        )
        dest = self.root / "ts_out"
        with self.mapper(1, paf_path=paf_file):
            out = Path(sub.run(reads_fa, self.baseline, "ont", dest, mode="auto"))
        receipt = json.loads((dest / "read-subtraction.json").read_text())
        ts_ids = set(gzip.open(dest / "terminal_safe_ids.txt.gz", "rt").read().splitlines())
        self.assertEqual(
            ts_ids,
            {"clipped_low_mq", "sec_near_end", "prim_near_end", "unmapped_r", "chain_comp"},
        )
        self.assertNotIn("interior_clean", ts_ids)
        self.assertNotIn("clipped_high_mq", ts_ids)
        self.assertEqual(receipt["terminal_safe"]["reads"], 5)
        self.assertEqual(receipt["terminal_safe"]["distance_bp"], sub.TERMINAL_SAFE_DIST)
        # Verify inline-written .fai and streaming SHA-256 match fresh FaiReadStore & content_hash byte-for-byte.
        inline_fai = (dest / "filtered_ont.fa.fai").read_bytes()
        rebuilt_dir = self.root / "rebuilt_fai"
        rebuilt_dir.mkdir()
        copied = rebuilt_dir / "filtered_ont.fa"
        shutil.copy2(out, copied)
        with FaiReadStore(copied, directory=rebuilt_dir):
            pass
        self.assertEqual(inline_fai, (rebuilt_dir / "filtered_ont.fa.fai").read_bytes())
        self.assertEqual(receipt["output_fasta"]["sha256"], content_hash(out))
        self.assertEqual(receipt["output_fai"]["sha256"], content_hash(dest / "filtered_ont.fa.fai"))
        # Tampering terminal_safe_ids.txt.gz must fail closed in verify().
        (dest / "terminal_safe_ids.txt.gz").write_bytes(gzip.compress(b"tampered\n"))
        with self.assertRaises(ValueError):
            sub.verify(receipt, platform="ont", parent=reads_fa, baseline=self.baseline)

    def test_iter_record_lengths_single_check_and_preverified_digests(self):
        from FamilyTools import content_hash

        with FaiReadStore(self.parent, directory=self.root) as store:
            with patch.object(store, "_check", wraps=store._check) as spy:
                pairs = list(store.iter_record_lengths())
                self.assertEqual(spy.call_count, 1)
                self.assertEqual(pairs, [("keep-z", 3), ("inside", 10000), ("keep-a", 2)])

        p_sha = content_hash(self.parent)
        b_sha = content_hash(self.baseline)
        dest_fast = self.root / "fast_pre"
        dest_strict = self.root / "strict_pre"
        with self.mapper(1):
            sub.run(
                self.parent,
                self.baseline,
                "hifi",
                dest_fast,
                mode="auto",
                strict=False,
                parent_sha256=p_sha,
                baseline_sha256=b_sha,
            )
            sub.run(self.parent, self.baseline, "hifi", dest_strict, mode="auto", strict=True)
        r_fast = json.loads((dest_fast / "read-subtraction.json").read_text())
        r_strict = json.loads((dest_strict / "read-subtraction.json").read_text())
        self.assertEqual(r_fast["output_fasta"]["sha256"], r_strict["output_fasta"]["sha256"])
        self.assertEqual(r_fast["parent_fasta"]["sha256"], r_strict["parent_fasta"]["sha256"])
        self.assertEqual(r_fast["baseline_fasta"]["sha256"], r_strict["baseline_fasta"]["sha256"])

    def test_verified_parent_digest_identity_strict_and_resume(self):
        import FamilyTools as tools

        with self.parent.open('rb') as stream:
            binding = sub.parent_digest_identity(self.parent, os.fstat(stream.fileno()))
        digest = tools.content_hash(self.parent)
        token = tools.stat_fingerprint(self.parent)
        with self.mapper(), patch.dict(os.environ, CGAT_STRICT_VERIFY='0', DEGAP_STRICT_HASH='0'):
            cases = [(binding, digest, False, False), (None, digest, False, True),
                     (binding, token, False, True), (binding, digest, True, True),
                     (dict(binding, ino=-1), '0' * 64, False, True)]
            for idx, (stamp, sha, strict, reread) in enumerate(cases):
                dest = self.root / f'digest{idx}'
                with self.subTest(idx=idx), patch.object(sub, 'content_hash', wraps=tools.content_hash) as hashed:
                    for _ in range(2):
                        hashed.reset_mock()
                        sub.run(self.parent, self.baseline, 'hifi', dest, mode='auto', strict=strict,
                                parent_sha256=sha, parent_identity=stamp)
                        self.assertEqual(any(Path(c.args[0]) == self.parent for c in hashed.call_args_list), reread)
                    receipt = json.loads((dest / 'read-subtraction.json').read_text())
                    self.assertEqual(receipt['parent_fasta']['sha256'], digest)
            st = self.parent.stat()
            self.parent.write_bytes(self.parent.read_bytes().replace(b'AAA', b'TTT'))
            os.utime(self.parent, ns=(st.st_atime_ns, st.st_mtime_ns))
            with patch.object(sub, '_FAST_VERIFY_FULL_HASH_MAX_BYTES', 1), self.assertRaisesRegex(ValueError, 'parent_fasta'):
                sub.run(self.parent, self.baseline, 'hifi', self.root / 'digest0', mode='auto', strict=False,
                        parent_sha256=digest, parent_identity=binding)

    def test_coalesced_ranges_verify_every_header_and_never_cross_skipped_bytes(self):
        self.parent.write_bytes(b'>a notes\r\nAC\r\nGT\r\n>b\nTC\n>skip\nAAA\n>c\nGG\n>d\nT')
        with FaiReadStore(self.parent, directory=self.root) as store:
            rows = store._rows
            acc = sub.PAFAccumulator(dict(store.iter_record_lengths()), self.ctx, {})
            def verdict(idx):
                return idx == 2, 'interior' if idx == 2 else 'unmapped'
            acc.paf_verdict_idx = verdict
            with patch.object(os, 'pread', wraps=os.pread) as pread:
                records = list(sub._parent_records(rows, store._file.fileno(), acc, None, True, False, None))
                spans = [(c.args[2], c.args[1]) for c in pread.call_args_list]
            self.assertEqual(spans, [(0, rows['b'][2]), (rows['c'][0], rows['d'][2] - rows['c'][0])])
            self.assertEqual([r[-1] for r in records], [b'ACGT\n', b'TC\n', None, b'GG\n', b'T\n'])
            corrupt = {'a': rows['a'], 'wrong': rows['b']}
            with self.assertRaisesRegex(ValueError, 'header mismatch: wrong'):
                list(sub._parent_records(corrupt, store._file.fileno(), None, 'failure', True, False, None))

    def test_interleaved_paf_full_payload_and_tag_projection(self):
        self.parent.write_text(''.join(f'>{k} x\n' + 'C' * 10000 + '\n' for k in ('a', 'b', 'bad', 'unseen')))
        primary = self.row('a', 350000)
        secondary = self.row('a', 100, tp='S').replace('s1:i:1000', 's1:i:850')
        other = self.row('b', 400000)
        bad = self.row('bad', 450000).rstrip() + '\tcm:i:-1\n'
        results = []
        for i, text in enumerate((primary + secondary + other + bad, secondary + bad + other + primary)):
            self.paf.write_text(text)
            dest = self.root / f'ordered{i}'
            with self.mapper(), patch.object(sub, '_PARENT_BATCH_BYTES', 1 if i == 0 else 4 << 20):
                sub.run(self.parent, self.baseline, 'hifi', dest, mode='auto')
            receipt = json.loads((dest / 'read-subtraction.json').read_text())
            results.append(([receipt[k] for k in ('counts', 'dv_summary', 'depth_summary', 'thresholds')],
                            [(dest / name).read_bytes() for name in ('filtered_hifi.fa', 'filtered_hifi.fa.fai',
                                                                     'subtracted_ids.txt.gz', 'terminal_safe_ids.txt.gz')]))
        self.assertEqual(*results)
        self.assertEqual(receipt['counts']['retention_reasons'], {'chain_competition': 1, 'invalid_tags': 1, 'unmapped': 1})
        self.assertEqual(gzip.decompress(results[0][1][2]), b'b\n')
        self.assertEqual(gzip.decompress(results[0][1][3]), b'a\nbad\nunseen\n')
        self.paf.write_text(primary.rstrip() + '\tcm:i:1\tcm:i:2\n')
        with self.assertRaisesRegex(ValueError, 'Duplicate PAF tag: cm'):
            sub.context(self.baseline, self.paf)
