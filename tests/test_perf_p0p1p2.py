"""Tests for DEGAP2.0 P0 (O(1) ONT quality store & shared cache), P1 (pre-subtracted parts reuse), and P2 (4 GiB kmer auto threshold + HiFi fallback)."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import runpy
import sqlite3
import sys
import tempfile
from types import SimpleNamespace as NS
import unittest
from unittest.mock import patch

from Bio import SeqIO
from Bio.Seq import Seq

BIN = Path(__file__).resolve().parents[1] / "bin"
sys.path.insert(0, str(BIN))

import ONTAssemblyReads as ont_mod
from AutoGapfillerPart1 import ReadsPreprocessor
from AutoGapfillerPart3 import JobExecutor
from ExternalReads import validate as validate_external
from FamilyGap import prepare_context
from FamilyTools import content_hash
from FindExtensionReads import FindExtensionReads
from GapFillDefaults import DEFAULT_KMER_AUTO_MAX_GB, add_options, use_kmers
import ReadSubtraction as rs_mod
import TelSeekerPart2


class P0IndexedONTQualityTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.reads = [
            ("r1", "AACCGTATGGCATGCTAGCT", "!#$%&()*+,-./0123456"),
            ("r2", "GTCAAAAGTCAAACCCGGTT", "ABCDEFGHIJKLMNOPQRST"),
            ("r3", "TGCATGCATGCAGGCCTTAA", "zyxwvutsrqponmlkjihg"),
            ("r4", "CGTACGTACGTAAACCGGTT", "9876543210abcdefghij"),
            ("r5", "GGCCAATTGGCCAATTACGT", "IIIIIHHHHHGGGGGFFFFF"),
        ]
        self.plain_fq = self.root / "ont.fastq"
        self.plain_fq.write_text(
            "".join(f"@{rid} desc\n{seq}\n+\n{qual}\n" for rid, seq, qual in self.reads)
        )
        self.gz_fq = self.root / "ont.fastq.gz"
        with gzip.open(self.gz_fq, "wt") as stream:
            for rid, seq, qual in self.reads:
                stream.write(f"@{rid} desc\n{seq}\n+\n{qual}\n")

    def _write_selected(self, records, name="selected.fa"):
        path = self.root / name
        path.write_text("".join(f">{rid}\n{seq}\n" for rid, seq in records))
        return path

    def test_uncompressed_offset_index_byte_exact_and_fail_closed(self):
        contract = ont_mod.source_contract(self.plain_fq)
        selected = self._write_selected([
            ("r3", self.reads[2][1]),  # forward
            ("r1", str(Seq(self.reads[0][1]).reverse_complement())),  # reverse complement
            ("r2", self.reads[1][1][3:16]),  # unique forward substring trim
            ("r4", str(Seq(self.reads[3][1][2:15]).reverse_complement())),  # unique rc substring trim
        ])
        ref_out = self.root / "ref.fq"
        idx_out = self.root / "idx.fq"
        # Reference output via full SQLite path
        ont_mod.restore_fastq(selected, contract, ref_out, self.root / "ref_cache")

        idx_cache = self.root / "offset_cache"
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            ont_mod.restore_fastq(selected, contract, idx_out, idx_cache)
            self.assertEqual(idx_out.read_bytes(), ref_out.read_bytes())

            db_path, = idx_cache.glob("*.offset.sqlite")
            receipt_path, = idx_cache.glob("*.offset.json")
            self.assertTrue(db_path.is_file() and receipt_path.is_file())

            # Second lookup hits offset index without rebuilding.
            with patch.object(ont_mod, "_build_offset_index", side_effect=AssertionError("rebuilt offset index")):
                ont_mod.restore_fastq(selected, contract, self.root / "idx2.fq", idx_cache)
            self.assertEqual((self.root / "idx2.fq").read_bytes(), ref_out.read_bytes())

            # Tampered SQLite index fails closed.
            orig_db = db_path.read_bytes()
            db_path.write_bytes(b"corrupt")
            with self.assertRaisesRegex(ValueError, "cache changed"):
                ont_mod.restore_fastq(selected, contract, self.root / "bad.fq", idx_cache)
            db_path.write_bytes(orig_db)

            # Tampered receipt fails closed.
            orig_rec = receipt_path.read_bytes()
            rec_obj = json.loads(orig_rec)
            rec_obj["db_sha256"] = "0" * 64
            receipt_path.write_text(json.dumps(rec_obj))
            with self.assertRaisesRegex(ValueError, "cache changed"):
                ont_mod.restore_fastq(selected, contract, self.root / "bad2.fq", idx_cache)
            receipt_path.write_bytes(orig_rec)

            # Changed source FASTQ fails closed.
            self.plain_fq.write_text(self.plain_fq.read_text().replace("ABCDEFGHIJKLMNOPQRST", "I" * 20))
            with self.assertRaisesRegex(ValueError, "FASTQ changed"):
                ont_mod.restore_fastq(selected, contract, self.root / "bad3.fq", idx_cache)

    def test_compressed_qblocks_full_and_subsetted_with_fallback_and_tamper_checks(self):
        contract = [dict(ont_mod.source_contract(self.gz_fq)[0], id_prefix="cgat_sub")]
        selected = self._write_selected([
            ("cgat_sub_1_4", self.reads[3][1]),
            ("cgat_sub_1_2", str(Seq(self.reads[1][1]).reverse_complement())),
            ("cgat_sub_1_1", self.reads[0][1][2:14]),
        ])
        ref_out = self.root / "ref_gz.fq"
        ont_mod.restore_fastq(selected, contract, ref_out, self.root / "ref_gz_cache")

        # 1. Full qblocks sidecar with small QBLOCK_RECORDS=2 to force multiple blocks.
        full_cache = self.root / "qblocks_full"
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0), patch.object(ont_mod, "QBLOCK_RECORDS", 2):
            full_out = self.root / "full_gz.fq"
            ont_mod.restore_fastq(selected, contract, full_out, full_cache)
            self.assertEqual(full_out.read_bytes(), ref_out.read_bytes())

            receipt_path, = full_cache.glob("*.qblocks.json")
            bin_path, = full_cache.glob("*.qblocks.bin")
            db_path, = full_cache.glob("*.qblocks.sqlite")
            receipt = json.loads(receipt_path.read_text())
            self.assertEqual(receipt["reads"], 5)
            self.assertEqual(receipt["blocks"], 3)

            # Second lookup must not reopen raw .fastq.gz.
            with patch.object(ont_mod, "_open_fastq_binary", side_effect=AssertionError("re-streamed raw gz")):
                ont_mod.restore_fastq(selected, contract, self.root / "full_gz2.fq", full_cache)
            self.assertEqual((self.root / "full_gz2.fq").read_bytes(), ref_out.read_bytes())

            # Tampered .qblocks.bin fails closed.
            orig_bin = bin_path.read_bytes()
            bin_path.write_bytes(b"X" * len(orig_bin))
            with self.assertRaisesRegex(ValueError, "cache changed"):
                ont_mod.restore_fastq(selected, contract, self.root / "t1.fq", full_cache)
            bin_path.write_bytes(orig_bin)

            # Tampered .qblocks.sqlite fails closed.
            orig_db = db_path.read_bytes()
            db_path.write_bytes(b"corrupt")
            with self.assertRaisesRegex(ValueError, "cache changed"):
                ont_mod.restore_fastq(selected, contract, self.root / "t2.fq", full_cache)
            db_path.write_bytes(orig_db)

        # 2. working_fasta-subsetted qblocks (retains only r2 and r4, with sibling .fai).
        working_fa = self.root / "filtered_ont.fa"
        w_lines = [
            f">cgat_sub_1_2\n{self.reads[1][1]}\n",
            f">cgat_sub_1_4\n{self.reads[3][1]}\n",
        ]
        working_fa.write_text("".join(w_lines))
        # Write valid .fai
        fai = Path(str(working_fa) + ".fai")
        off1 = len(">cgat_sub_1_2\n")
        off2 = len(w_lines[0]) + len(">cgat_sub_1_4\n")
        fai.write_text(f"cgat_sub_1_2\t20\t{off1}\t20\t21\n" f"cgat_sub_1_4\t20\t{off2}\t20\t21\n")

        sub_cache = self.root / "qblocks_sub"
        in_subset = self._write_selected([
            ("cgat_sub_1_4", self.reads[3][1]),
            ("cgat_sub_1_2", str(Seq(self.reads[1][1]).reverse_complement())),
        ], name="in_subset.fa")
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            sub_out = self.root / "sub_out.fq"
            ont_mod.restore_fastq(in_subset, contract, sub_out, sub_cache, working_fasta=working_fa)
            sub_db, = sub_cache.glob("*.qblocks.sqlite")
            conn = sqlite3.connect(sub_db)
            try:
                stored_ids = sorted(row[0] for row in conn.execute("SELECT id FROM reads").fetchall())
            finally:
                conn.close()
            self.assertEqual(stored_ids, ["cgat_sub_1_2", "cgat_sub_1_4"])

            # Defensive fallback when requesting a read outside working_fasta (cgat_sub_1_1).
            fb_out = self.root / "fb_out.fq"
            ont_mod.restore_fastq(selected, contract, fb_out, sub_cache, working_fasta=working_fa)
            self.assertEqual(fb_out.read_bytes(), ref_out.read_bytes())

            # Read absent from original FASTQ still fails closed.
            absent = self._write_selected([("cgat_sub_1_999", "ACGTACGTACGT")], name="absent.fa")
            with self.assertRaisesRegex(ValueError, "missing"):
                ont_mod.restore_fastq(absent, contract, self.root / "absent.fq", sub_cache, working_fasta=working_fa)

    def test_qblocks_concurrent_lock_builds_once(self):
        contract = [dict(ont_mod.source_contract(self.gz_fq)[0], id_prefix="cgat_par")]
        selected = self._write_selected([("cgat_par_1_3", self.reads[2][1])], name="par.fa")
        par_cache = self.root / "par_cache"
        build_calls = []
        orig_build = ont_mod._build_qblocks_sidecar

        def wrapped_build(*args, **kwargs):
            build_calls.append(1)
            return orig_build(*args, **kwargs)

        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0), patch.object(
            ont_mod, "_build_qblocks_sidecar", side_effect=wrapped_build
        ):
            def worker(idx):
                out_p = self.root / f"par_out_{idx}.fq"
                ont_mod.restore_fastq(selected, contract, out_p, par_cache)
                return out_p.read_bytes()

            with ThreadPoolExecutor(max_workers=4) as pool:
                results = list(pool.map(worker, range(4)))

        self.assertEqual(len(build_calls), 1)
        self.assertEqual(len(set(results)), 1)

    def test_shared_cache_resolution_and_worker_env_propagation(self):
        out1 = self.root / "gap1"
        out2 = self.root / "gap2"
        out1.mkdir()
        out2.mkdir()
        shared_dir = self.root / "species_ont_cache"

        # 1. Explicit base.ont_quality_cache takes precedence over env var and default.
        b_explicit = NS(out=str(out1), ont_quality_cache=str(self.root / "explicit_cache"))
        with patch.dict(os.environ, {"DEGAP_ONT_QUALITY_CACHE": str(shared_dir)}):
            self.assertEqual(ont_mod.resolve_quality_cache_dir(b_explicit), (self.root / "explicit_cache").resolve())

        # 2. DEGAP_ONT_QUALITY_CACHE takes precedence over <out>/ont-quality-cache.
        b_env = NS(out=str(out1))
        with patch.dict(os.environ, {"DEGAP_ONT_QUALITY_CACHE": str(shared_dir)}):
            self.assertEqual(ont_mod.resolve_quality_cache_dir(b_env), shared_dir.resolve())

        # 3. Default falls back to <out>/ont-quality-cache when env var is unset.
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("DEGAP_ONT_QUALITY_CACHE", None)
            self.assertEqual(ont_mod.resolve_quality_cache_dir(b_env), (out1 / "ont-quality-cache").resolve())

        # 4. FamilyGap.prepare_context honors DEGAP_ONT_QUALITY_CACHE across distinct gap dirs.
        ont_fa = self.root / "working_ont.fa"
        ont_fa.write_text(">r1\n" + self.reads[0][1] + "\n")
        for gdir in (out1, out2):
            base = NS(
                out=str(gdir),
                data_type="ont",
                kmer_filter=False,
                original_reads_info={"original_ont": str(self.plain_fq), "working_ont": str(ont_fa)},
                reads_info={"original_ont": str(self.plain_fq), "working_ont": str(ont_fa)},
            )
            with patch.dict(os.environ, {"DEGAP_ONT_QUALITY_CACHE": str(shared_dir)}):
                prepare_context(base, {"edge": 500})
            self.assertEqual(Path(base.ont_quality_cache), shared_dir.resolve())

        # 5. AutoGapfillerPart3.JobExecutor._worker_env defaults to <main_out>/ont-quality-cache
        #    and respects external DEGAP_ONT_QUALITY_CACHE.
        ex = object.__new__(JobExecutor)
        ex.main_output_dir = self.root / "autogap_main"
        ex.workers = 2
        ex.total_cpu = 4
        ex.runtime_dir = None
        ex.job_config = {"degap_params": {}}
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("DEGAP_ONT_QUALITY_CACHE", None)
            env_default = ex._worker_env()
            self.assertEqual(
                Path(env_default["DEGAP_ONT_QUALITY_CACHE"]),
                (ex.main_output_dir / "ont-quality-cache").resolve(),
            )
        with patch.dict(os.environ, {"DEGAP_ONT_QUALITY_CACHE": str(shared_dir)}):
            env_ext = ex._worker_env()
            self.assertEqual(Path(env_ext["DEGAP_ONT_QUALITY_CACHE"]), shared_dir.resolve())

        # 6. TelSeekerPart2.prepare_base_object shares <out_dir>/ont-quality-cache or external env.
        tel_out = self.root / "telseeker_out"
        tel_work = tel_out / "part2.chr.end.job" / "Chr1.R"
        (tel_work / "processed_reads").mkdir(parents=True)
        (tel_out / "ONT.reads.stat").write_text("Number\t1\nMaxLength\t20\nSeedLength\t30\n")
        (tel_work / "processed_reads" / "ont_reads.fa").write_text(">r1\n" + self.reads[0][1] + "\n")
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("DEGAP_ONT_QUALITY_CACHE", None)
            tb = TelSeekerPart2.prepare_base_object(
                "Chr1.R", tel_work, tel_out, 20, 41, 2, 500, original_ont=str(self.plain_fq)
            )
            self.assertEqual(Path(tb.ont_quality_cache), (tel_out / "ont-quality-cache").resolve())
            tb.readsDict.close()
        with patch.dict(os.environ, {"DEGAP_ONT_QUALITY_CACHE": str(shared_dir)}):
            tb2 = TelSeekerPart2.prepare_base_object(
                "Chr1.R", tel_work, tel_out, 20, 41, 2, 500, original_ont=str(self.plain_fq)
            )
            self.assertEqual(Path(tb2.ont_quality_cache), shared_dir.resolve())
            tb2.readsDict.close()


class P1PreSubtractedPartsReuseTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def _make_pre_subtracted_fixture(self, kind="ont"):
        conv_dir = self.root / f"conv_{kind}"
        conv_dir.mkdir()
        raw = self.root / f"raw_{kind}.fq"
        seq = "ACGTACGTACGTACGTACGT"
        raw.write_text(f"@read1\n{seq}\n+\n{'I' * len(seq)}\n@read2\n{'T' * 20}\n+\n{'I' * 20}\n")
        binding = {
            "recipe": "cgat.reads-to-fasta.v2",
            "inputs": [{"path": str(raw.resolve()), "sha256": content_hash(raw)}],
            "id_recipe": "cgat_<binding16>_<input_index>_<record_index>",
        }
        key = hashlib.sha256(json.dumps(binding, sort_keys=True, separators=(",", ":")).encode()).hexdigest()[:16]
        parent_fa = conv_dir / f"reads_{key}.fa"
        rid1 = f"cgat_{key}_1_1"
        rid2 = f"cgat_{key}_1_2"
        parent_fa.write_text(f">{rid1}\n{seq}\n>{rid2}\n{'T' * 20}\n")
        parent_fai = Path(str(parent_fa) + ".fai")
        off1 = len(f">{rid1}\n")
        off2 = off1 + 21 + len(f">{rid2}\n")
        parent_fai.write_text(f"{rid1}\t20\t{off1}\t20\t21\n{rid2}\t20\t{off2}\t20\t21\n")
        read_ids = conv_dir / "read_ids.tsv.gz"
        read_ids.write_bytes(b"id-map")
        conv_json = conv_dir / "conversion.json"
        conv_json.write_text(json.dumps({
            "schema": "cgat.refinement-reads",
            "schema_version": 1,
            "binding": binding,
            "reads": 2,
            "bases": 40,
            "outputs": {p.name: content_hash(p) for p in (parent_fa, parent_fai, read_ids)},
        }))

        baseline = self.root / "genome.fa"
        baseline.write_text(">chr1\n" + "ACGT" * 50 + "\n")

        sub_dir = conv_dir / "subtracted" / "subkey"
        sub_dir.mkdir(parents=True)
        sub_fa = sub_dir / f"filtered_{kind}.fa"
        sub_fa.write_text(f">{rid1}\n{seq}\n")
        sub_fai = Path(str(sub_fa) + ".fai")
        sub_fai.write_text(f"{rid1}\t20\t{off1}\t20\t21\n")
        sub_ids = sub_dir / "subtracted_ids.txt.gz"
        with gzip.open(sub_ids, "wt") as stream:
            stream.write(rid2 + "\n")
        sub_receipt = sub_dir / "read-subtraction.json"
        sub_receipt.write_text(json.dumps({
            "schema": rs_mod.SCHEMA,
            "mode": "auto",
            "platform": kind,
            "parent_fasta": {"path": str(parent_fa.resolve()), "size": parent_fa.stat().st_size, "sha256": content_hash(parent_fa)},
            "baseline_fasta": {"path": str(baseline.resolve()), "size": baseline.stat().st_size, "sha256": content_hash(baseline)},
            "output_fasta": {"path": str(sub_fa.resolve()), "size": sub_fa.stat().st_size, "sha256": content_hash(sub_fa)},
            "output_fai": {"path": str(sub_fai.resolve()), "size": sub_fai.stat().st_size, "sha256": content_hash(sub_fai)},
            "subtracted_ids": {"path": str(sub_ids.resolve()), "size": sub_ids.stat().st_size, "sha256": content_hash(sub_ids)},
            "counts": {"total": 2, "retained": 1, "subtracted": 1, "output_reads": 1, "output_bp": 20},
        }))

        parts_dir = sub_dir / "degap-parts-v1"
        parts_dir.mkdir()
        chunk = parts_dir / "chunk-00000001.fa"
        chunk.write_bytes(sub_fa.read_bytes())
        (parts_dir / "parts.json").write_text(json.dumps({
            "schema": "cgat.degap-parts.v1",
            "size": 100000,
            "conversion_sha256": content_hash(sub_receipt),
            "outputs": {chunk.name: content_hash(chunk)},
        }))
        return raw, baseline, sub_fa, sub_receipt, parts_dir, chunk

    def test_external_reads_validates_pre_subtracted_parts_via_manifest_without_digest_scan(self):
        raw, baseline, sub_fa, sub_receipt, parts_dir, chunk = self._make_pre_subtracted_fixture("ont")
        out_dir = self.root / "job_out"
        with patch("ExternalReads._digest", side_effect=AssertionError("must not scan FASTA records")), patch.object(
            rs_mod, "verify", return_value=None
        ):
            info = validate_external("ont", [raw], sub_fa, parts_dir, out_dir, sub_receipt, baseline=baseline)
        self.assertEqual(info["parts"], str(parts_dir.resolve()))
        self.assertIn("parts_manifest_sha256", info)

        # Tampered chunk fails closed.
        chunk.write_bytes(chunk.read_bytes() + b">extra\nAAAA\n")
        with patch.object(rs_mod, "verify", return_value=None):
            with self.assertRaisesRegex(ValueError, "Invalid or changed prepared FASTA parts"):
                validate_external("ont", [raw], sub_fa, parts_dir, out_dir, sub_receipt, baseline=baseline)

    def _fake_seqkit_which(self):
        fake_seqkit = self.root / "fake_seqkit"
        fake_seqkit.write_text("#!/bin/sh\nexit 99\n")
        fake_seqkit.chmod(0o755)
        real_which = __import__("shutil").which
        return lambda cmd, *a, **kw: str(fake_seqkit) if cmd == "seqkit" else real_which(cmd, *a, **kw)

    def test_autogapfiller_part1_reuses_pre_subtracted_parts_without_seqkit_split(self):
        raw, baseline, sub_fa, sub_receipt, parts_dir, _ = self._make_pre_subtracted_fixture("hifi")
        pre = ReadsPreprocessor(self.root / "auto_out")
        with patch("PreparedReads.shutil.which", side_effect=self._fake_seqkit_which()), patch.object(
            rs_mod, "verify", return_value=None
        ), patch.object(
            pre, "_generate_stats", return_value={"Number": 2, "TolalLenth": 40, "MaxLength": 20, "MeanLength": 20.0, "SeedLength": 30}
        ), patch.object(
            ReadsPreprocessor, "split_pool", side_effect=AssertionError("must not run seqkit split")
        ), patch("subprocess.run", side_effect=AssertionError("unexpected subprocess call")):
            result = pre.process(
                hifi_reads=[str(raw)],
                prepared_hifi_fasta=str(sub_fa),
                prepared_hifi_parts=str(parts_dir),
                prepared_hifi_manifest=str(sub_receipt),
                routing={"baseline": str(baseline), "read_subtraction": "off", "kmer_mode": "on"},
            )
        self.assertTrue((pre.output_dir / "hifi_reads_part").samefile(parts_dir))
        self.assertEqual(result["read_subtraction"], "off")

    def test_degap_cli_ctglinker_and_telseeker_reuse_pre_subtracted_parts_without_split_or_index_db(self):
        raw, baseline, sub_fa, sub_receipt, parts_dir, _ = self._make_pre_subtracted_fixture("ont")
        for mode, extra_args, target_cls_mod, target_cls_name in [
            ("ctglinker", ["--ctgseq", str(baseline)], "CtgLinker", "CtgLinker"),
            ("telseeker", ["--genome", str(baseline), "--motif", "TTTAGGG", "-e", "chr1.R"], "TelSeeker", "TelSeeker"),
        ]:
            out = self.root / f"out_{mode}"
            out.mkdir()
            (out / "ONT.reads.stat").write_text("Number\t2\nTolalLenth\t40\nMaxLength\t20\nMeanLength\t20\nSeedLength\t30\n")
            argv = [
                "DEGAP.py", "--mode", mode, "-o", str(out), *extra_args,
                "--ont", str(raw),
                "--prepared-ont-fasta", str(sub_fa),
                "--prepared-ont-parts", str(parts_dir),
                "--prepared-ont-manifest", str(sub_receipt),
                "--read-subtraction", "off",
                "--kmer-mode", "on",
                "--remove", "3",
            ]
            with patch.object(sys, "argv", argv), patch(
                "PreparedReads.shutil.which", side_effect=self._fake_seqkit_which()
            ), patch.object(rs_mod, "verify", return_value=None), patch.object(
                ReadsPreprocessor, "split_pool", side_effect=AssertionError("must not split pre-subtracted parts")
            ), patch.object(
                SeqIO, "index_db", side_effect=AssertionError("must not build legacy SQLite index_db for pre-subtracted pool")
            ), patch(f"{target_cls_mod}.{target_cls_name}") as mock_runner:
                if mode == "telseeker":
                    mock_runner.return_value.run.return_value = "skipped"
                runpy.run_path(str(BIN / "DEGAP.py"))
            self.assertTrue((out / "ont_reads_part").samefile(parts_dir))
            mock_runner.assert_called_once()


class P2KmerAutoThresholdAndFallbackTests(unittest.TestCase):
    def test_default_kmer_auto_max_gb_is_4_gib_and_cli_override_works(self):
        self.assertEqual(DEFAULT_KMER_AUTO_MAX_GB, 4.0)
        dummy = Path(__file__)

        class FakeStat:
            def __init__(self, size):
                self.st_size = size

        four_gib = 4 * (2 ** 30)
        with patch.object(Path, "stat", return_value=FakeStat(four_gib)):
            self.assertFalse(use_kmers({"kmer_mode": "auto"}, dummy))
        with patch.object(Path, "stat", return_value=FakeStat(four_gib + 1)):
            self.assertTrue(use_kmers({"kmer_mode": "auto"}, dummy))

        parser = argparse.ArgumentParser()
        add_options(parser, parser, gapfill=True)
        opts_default = vars(parser.parse_args(["--kmer-mode", "auto"]))
        with patch.object(Path, "stat", return_value=FakeStat(5 * (2 ** 30))):
            self.assertTrue(use_kmers(opts_default, dummy))
        opts_override = vars(parser.parse_args(["--kmer-mode", "auto", "--kmer-auto-max-gb", "10"]))
        with patch.object(Path, "stat", return_value=FakeStat(5 * (2 ** 30))):
            self.assertFalse(use_kmers(opts_override, dummy))
        with patch.object(Path, "stat", return_value=FakeStat(11 * (2 ** 30))):
            self.assertTrue(use_kmers(opts_override, dummy))

    def test_mixed_mode_hifi_fewer_than_3_kmer_hits_falls_back_to_direct_mapping(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            full_hifi = root / "full_hifi.fa"
            full_hifi.write_text(">h1\nACGT\n")
            cand_fa = root / "hifi_kmer_cand.fa"
            finder = object.__new__(FindExtensionReads)
            finder.strict_tools = True
            finder.kmer_num = 20
            finder.kmer_size = 41
            finder.roundInput = NS(
                inputSeq="seed",
                hifiInputSeq="hifi.seed",
                ontInputSeq="ont.seed",
                elongation=NS(
                    roundDir=str(root),
                    base=NS(
                        data_type="mixed",
                        tag="left",
                        flag="left",
                        thread=4,
                        kmer_filter={"hifi": True, "ont": True},
                    ),
                ),
            )
            for count in (0, 1, 2, 3):
                cand_fa.write_text("".join(f">c{i}\nACGT\n" for i in range(count)))
                kmer_ret = str(cand_fa) if count > 0 else None
                with patch.object(finder, "kmerfilter", return_value=kmer_ret), patch.object(
                    finder, "_get_reads_path", return_value=str(full_hifi)
                ), patch.object(finder, "_single_process_minimap2", return_value=("bam", "cmd", "out")) as mapper:
                    res = finder.minimap2()
                self.assertEqual(res, ("bam", "cmd", "out"))
                expected = str(full_hifi if count < 3 else cand_fa)
                self.assertEqual(mapper.call_args.args[0], expected)


class Round2ReviewFixTests(unittest.TestCase):
    """Regression tests closing all DEGAP-side P1/P2 findings from independent review."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def _write_large_fastq_gz(self, path, seq_body, qual_char, n_reads=220):
        """Write a >= 1 MiB gzipped FASTQ (high-entropy seq/qual variation or incompressible length)."""
        # Use pseudo-random deterministic DNA so gzip stays > 1 MiB cleanly without huge memory.
        bases = "ACGT"
        with gzip.open(path, "wb", compresslevel=1) as fh:
            for i in range(1, n_reads + 1):
                # 24,000 bp pseudo-random per read -> ~220 * 24000 / 4 ~ 1.3 MiB gzipped
                rng_seed = i * 2654435761
                chunk = bytes(
                    ord(bases[((rng_seed + j * 1103515245) >> 16) & 3])
                    for j in range(256)
                )
                seq = (seq_body.encode("ascii") + chunk * 96) if i == 1 else (chunk * 96)
                qual = (qual_char.encode("ascii") * len(seq))
                fh.write(f"@r{i}\n".encode("ascii") + seq + b"\n+\n" + qual + b"\n")
        return path

    def test_p1_1_large_parts_truncation_and_manifest_tamper_fail_closed(self):
        from FamilyTools import full_stat_fingerprint

        conv_dir = self.root / "conv_large"
        conv_dir.mkdir()
        raw = self.root / "raw.fa"
        # Build a >= 1 MiB FASTA pool (1.1 MiB)
        rec = ">cgat_0123456789abcdef_1_1\n" + ("ACGT" * 280_000) + "\n"
        raw.write_text(rec)
        binding = {
            "recipe": "cgat.reads-to-fasta.v2",
            "id_recipe": "cgat_<binding16>_<input_index>_<record_index>",
            "inputs": [{"path": str(raw.resolve()), "sha256": content_hash(raw)}],
        }
        key = hashlib.sha256(json.dumps(binding, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        fa = conv_dir / f"reads_{key[:16]}.fa"
        fa.write_text(rec)
        fai = conv_dir / (fa.name + ".fai")
        fai.write_text(f"cgat_0123456789abcdef_1_1\t{4 * 280_000}\t27\t{4 * 280_000}\t{4 * 280_000 + 1}\n")
        ids_gz = conv_dir / "read_ids.tsv.gz"
        with gzip.open(ids_gz, "wt") as fh:
            fh.write("converted_id\tinput_index\trecord_index\toriginal_id\n")
        manifest = conv_dir / "conversion.json"
        st_raw = raw.stat()
        st_fa = fa.stat()
        manifest.write_text(json.dumps({
            "schema": "cgat.refinement-reads",
            "schema_version": 1,
            "binding": binding,
            "reads": 1,
            "bases": 4 * 280_000,
            "input_stats": {str(raw.resolve()): {"size": st_raw.st_size, "mtime_ns": st_raw.st_mtime_ns}},
            "output_stats": {fa.name: {"size": st_fa.st_size, "mtime_ns": st_fa.st_mtime_ns}},
            "outputs": {fa.name: content_hash(fa), fai.name: content_hash(fai), "read_ids.tsv.gz": content_hash(ids_gz)},
        }))
        parts_dir = conv_dir / "degap-parts-v1"
        parts_dir.mkdir()
        chunk = parts_dir / "chunk-00000001.fa"
        chunk.write_bytes(fa.read_bytes())
        orig_sha = content_hash(chunk)
        orig_fast = full_stat_fingerprint(chunk)
        parts_json = parts_dir / "parts.json"
        parts_payload = {
            "schema": "cgat.degap-parts.v1",
            "size": 100000,
            "conversion_sha256": content_hash(manifest),
            "digest_mode": "stat-v2",
            "pool_sha256": content_hash(fa),
            "pool_stat": ont_mod.file_stat_identity(fa),
            "total_bytes": fa.stat().st_size,
            "outputs": {chunk.name: orig_fast},
            "sha256_outputs": {chunk.name: orig_sha},
        }
        parts_json.write_text(json.dumps(parts_payload))
        out_dir = self.root / "job_out"

        # Valid >= 1 MiB parts pass cleanly.
        info = validate_external("ont", [raw], fa, parts_dir, out_dir, manifest)
        self.assertEqual(info["parts"], str(parts_dir.resolve()))

        # (a) stat-v2 permits metadata drift only after verifying the byte SHA.
        # Exercise the fallback, then tamper ONLY with the content digest.
        drift = dict(parts_payload, outputs={chunk.name: "0" * 64})
        parts_json.write_text(json.dumps(drift))
        self.assertEqual(validate_external("ont", [raw], fa, parts_dir, out_dir, manifest)["parts"],
                         str(parts_dir.resolve()))
        bad_payload = dict(drift, sha256_outputs={chunk.name: "0" * 64})
        parts_json.write_text(json.dumps(bad_payload))
        with self.assertRaisesRegex(ValueError, "Invalid or changed prepared FASTA parts"):
            validate_external("ont", [raw], fa, parts_dir, out_dir, manifest)
        parts_json.write_text(json.dumps(parts_payload))

        # (b) Truncating the cached shard to a non-empty FASTA prefix fails closed!
        chunk.write_bytes(b">cgat_0123456789abcdef_1_1\nACGT\n")
        with self.assertRaisesRegex(ValueError, "Invalid or changed prepared FASTA parts"):
            validate_external("ont", [raw], fa, parts_dir, out_dir, manifest)

    def test_p1_2_shadow_subtraction_validates_parent_conversion_sealed_parts_while_auto_requires_sub_seal(self):
        conv_dir = self.root / "conv_shadow"
        conv_dir.mkdir()
        raw = self.root / "raw_shadow.fa"
        raw.write_text(">r1\nACGTACGTACGTACGTACGT\n")
        binding = {
            "recipe": "cgat.reads-to-fasta.v2",
            "id_recipe": "cgat_<binding16>_<input_index>_<record_index>",
            "inputs": [{"path": str(raw.resolve()), "sha256": content_hash(raw)}],
        }
        key = hashlib.sha256(json.dumps(binding, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        parent_fa = conv_dir / f"reads_{key[:16]}.fa"
        parent_fa.write_text(f">cgat_{key[:16]}_1_1\nACGTACGTACGTACGTACGT\n")
        parent_fai = conv_dir / (parent_fa.name + ".fai")
        parent_fai.write_text(f"cgat_{key[:16]}_1_1\t20\t27\t20\t21\n")
        ids_gz = conv_dir / "read_ids.tsv.gz"
        with gzip.open(ids_gz, "wt") as fh:
            fh.write("converted_id\tinput_index\trecord_index\toriginal_id\n")
        conv_manifest = conv_dir / "conversion.json"
        conv_manifest.write_text(json.dumps({
            "schema": "cgat.refinement-reads",
            "schema_version": 1,
            "binding": binding,
            "reads": 1,
            "bases": 20,
            "outputs": {
                parent_fa.name: content_hash(parent_fa),
                parent_fai.name: content_hash(parent_fai),
                "read_ids.tsv.gz": content_hash(ids_gz),
            },
        }))
        parent_parts = conv_dir / "degap-parts-v1"
        parent_parts.mkdir()
        p_chunk = parent_parts / "chunk-00000001.fa"
        p_chunk.write_bytes(parent_fa.read_bytes())
        (parent_parts / "parts.json").write_text(json.dumps({
            "schema": "cgat.degap-parts.v1",
            "size": 100000,
            "conversion_sha256": content_hash(conv_manifest),
            "digest_mode": "sha256",
            "pool_sha256": content_hash(parent_fa),
            "pool_stat": ont_mod.file_stat_identity(parent_fa),
            "total_bytes": parent_fa.stat().st_size,
            "outputs": {p_chunk.name: content_hash(p_chunk)},
            "sha256_outputs": {p_chunk.name: content_hash(p_chunk)},
        }))

        baseline = self.root / "baseline.fa"
        baseline.write_text(">chr1\n" + "A" * 100 + "\n")
        shadow_dir = conv_dir / "subtracted" / "shadow1"
        shadow_dir.mkdir(parents=True)
        shadow_receipt = shadow_dir / "read-subtraction.json"
        shadow_receipt.write_text(json.dumps({
            "schema": rs_mod.SCHEMA,
            "mode": "shadow",
            "platform": "hifi",
            "parent_fasta": {"path": str(parent_fa.resolve()), "size": parent_fa.stat().st_size, "sha256": content_hash(parent_fa)},
            "output_fasta": {"path": str(parent_fa.resolve()), "size": parent_fa.stat().st_size, "sha256": content_hash(parent_fa)},
            "counts": {"total": 1, "retained": 1, "subtracted": 0, "output_reads": 1, "output_bp": 20},
        }))
        out_dir = self.root / "out_shadow"
        with patch.object(rs_mod, "verify", return_value=None):
            info = validate_external("hifi", [raw], parent_fa, parent_parts, out_dir, shadow_receipt, baseline=baseline)
        self.assertEqual(info["parts"], str(parent_parts.resolve()))

        # Auto receipt MUST reject parent conversion-sealed parts (requires read-subtraction.json seal).
        auto_dir = conv_dir / "subtracted" / "auto1"
        auto_dir.mkdir(parents=True)
        auto_fa = auto_dir / "filtered_hifi.fa"
        auto_fa.write_bytes(parent_fa.read_bytes())
        auto_receipt = auto_dir / "read-subtraction.json"
        auto_receipt.write_text(json.dumps({
            "schema": rs_mod.SCHEMA,
            "mode": "auto",
            "platform": "hifi",
            "parent_fasta": {"path": str(parent_fa.resolve()), "size": parent_fa.stat().st_size, "sha256": content_hash(parent_fa)},
            "output_fasta": {"path": str(auto_fa.resolve()), "size": auto_fa.stat().st_size, "sha256": content_hash(auto_fa)},
            "counts": {"total": 1, "retained": 1, "subtracted": 0, "output_reads": 1, "output_bp": 20},
        }))
        with patch.object(rs_mod, "verify", return_value=None):
            with self.assertRaisesRegex(ValueError, "Invalid or changed prepared FASTA parts"):
                validate_external("hifi", [raw], auto_fa, parent_parts, out_dir, auto_receipt, baseline=baseline)

    def test_p1_3_subset_miss_rejects_duplicate_plain_id_and_noncanonical_normalized_id(self):
        # (a) Duplicate plain ID 'r' with identical bases ACGT and differing qualities IIII vs !!!!
        dup_gz = self.root / "dup_plain.fq.gz"
        with gzip.open(dup_gz, "wt") as fh:
            fh.write("@keep\nTTTT\n+\nHHHH\n@r\nACGT\n+\nIIII\n@r\nACGT\n+\n!!!!\n")
        wf_plain = self.root / "wf_plain.fa"
        wf_plain.write_text(">keep\nTTTT\n")
        sel_dup = self.root / "sel_dup.fa"
        sel_dup.write_text(">r\nACGT\n")
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            with self.assertRaisesRegex(ValueError, "Duplicate ONT read ID"):
                ont_mod.restore_fastq(
                    sel_dup, ont_mod.source_contract(dup_gz), self.root / "dup.fq", self.root / "c_dup",
                    working_fasta=wf_plain,
                )

        # (a2) Duplicate plain ID across two separate plain files
        p1 = self.root / "plain1.fq.gz"
        p2 = self.root / "plain2.fq.gz"
        with gzip.open(p1, "wt") as fh:
            fh.write("@keep\nTTTT\n+\nHHHH\n@r\nACGT\n+\nIIII\n")
        with gzip.open(p2, "wt") as fh:
            fh.write("@r\nACGT\n+\n!!!!\n")
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            with self.assertRaisesRegex(ValueError, "Duplicate ONT read ID"):
                ont_mod.restore_fastq(
                    sel_dup, ont_mod.source_contract([p1, p2]), self.root / "dup2.fq", self.root / "c_dup2",
                    working_fasta=wf_plain,
                )

        # (b) Non-canonical normalized ID cgat_X_1_01 on subset miss must fail closed!
        norm_gz = self.root / "norm.fq.gz"
        with gzip.open(norm_gz, "wt") as fh:
            fh.write("@orig1\nACGT\n+\nIIII\n@orig2\nGGGG\n+\nHHHH\n")
        wf_norm = self.root / "wf_norm.fa"
        wf_norm.write_text(">cgat_X_1_2\nGGGG\n")
        sel_noncanon = self.root / "sel_noncanon.fa"
        sel_noncanon.write_text(">cgat_X_1_01\nACGT\n")
        contract = [dict(ont_mod.source_contract(norm_gz)[0], id_prefix="cgat_X")]
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            with self.assertRaisesRegex(ValueError, "missing from original FASTQ"):
                ont_mod.restore_fastq(
                    sel_noncanon, contract, self.root / "nc.fq", self.root / "c_nc",
                    working_fasta=wf_norm,
                )

    def test_p1_4_same_size_same_mtime_large_fastq_replacement_never_replays_stale_qblocks(self):
        # Build a >= 1 MiB uncompressed FASTQ AND a >= 1 MiB gzipped FASTQ
        big_plain = self.root / "big_plain.fq"
        unique_prefix = "GATTACACGTTAGCA"
        seq1 = unique_prefix + ("ACGT" * 300_000)  # 1.2 MiB sequence -> ~2.4 MiB FASTQ
        big_plain.write_text(f"@r1\n{seq1}\n+\n" + ("I" * len(seq1)) + "\n")
        orig_stat = big_plain.stat()
        sel = self.root / "sel_big.fa"
        sel.write_text(f">r1\n{unique_prefix}\n")
        cache = self.root / "cache_p14"
        out1 = self.root / "out1.fq"
        c1 = ont_mod.source_contract(big_plain)
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            ont_mod.restore_fastq(sel, c1, out1, cache)
        self.assertIn("\n+\n" + ("I" * len(unique_prefix)) + "\n", out1.read_text())

        # Replace with same-size file and restore exact mtime via os.utime (new inode + ctime!)
        repl = self.root / "big_plain_repl.fq"
        repl.write_text(f"@r1\n{seq1}\n+\n" + ("!" * len(seq1)) + "\n")
        os.utime(repl, ns=(orig_stat.st_atime_ns, orig_stat.st_mtime_ns))
        os.replace(repl, big_plain)
        self.assertEqual(big_plain.stat().st_size, orig_stat.st_size)
        self.assertEqual(big_plain.stat().st_mtime_ns, orig_stat.st_mtime_ns)

        # (1) Reusing old contract MUST reject
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            with self.assertRaisesRegex(ValueError, "Original ONT FASTQ changed"):
                ont_mod.restore_fastq(sel, c1, self.root / "out_oldc.fq", cache)

        # (2) Even a manual contract WITHOUT 'stat' MUST NOT replay stale qualities!
        manual_contract = [{"path": str(big_plain.resolve()), "sha256": c1[0]["sha256"]}]
        out2 = self.root / "out2.fq"
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            ont_mod.restore_fastq(sel, manual_contract, out2, cache)
        self.assertIn("\n+\n" + ("!" * len(unique_prefix)) + "\n", out2.read_text())

        # Now repeat same-size, same-mtime replacement on a >= 1 MiB .fastq.gz qblocks sidecar!
        big_gz = self.root / "big.fq.gz"
        gz_a = self.root / "a.fq.gz"
        gz_b = self.root / "b.fq.gz"
        block_seq = unique_prefix.encode("ascii") + (b"ACGT" * 270_000)  # 1.08 MiB
        with gzip.GzipFile(gz_a, "wb", compresslevel=0, mtime=0) as fh:
            fh.write(b"@r1\n" + block_seq + b"\n+\n" + (b"I" * len(block_seq)) + b"\n")
        with gzip.GzipFile(gz_b, "wb", compresslevel=0, mtime=0) as fh:
            fh.write(b"@r1\n" + block_seq + b"\n+\n" + (b"!" * len(block_seq)) + b"\n")
        self.assertGreaterEqual(gz_a.stat().st_size, 1024 * 1024)
        self.assertEqual(gz_a.stat().st_size, gz_b.stat().st_size)
        os.replace(gz_a, big_gz)
        gz_stat = big_gz.stat()
        c_gz1 = ont_mod.source_contract(big_gz)
        cache_gz = self.root / "cache_gz_p14"
        out_gz1 = self.root / "out_gz1.fq"
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            ont_mod.restore_fastq(sel, c_gz1, out_gz1, cache_gz)
        self.assertIn("\n+\n" + ("I" * len(unique_prefix)) + "\n", out_gz1.read_text())

        os.utime(gz_b, ns=(gz_stat.st_atime_ns, gz_stat.st_mtime_ns))
        os.replace(gz_b, big_gz)
        self.assertEqual(big_gz.stat().st_size, gz_stat.st_size)
        self.assertEqual(big_gz.stat().st_mtime_ns, gz_stat.st_mtime_ns)

        # Manual contract without 'stat' must NOT replay old qblocks!
        manual_gz = [{"path": str(big_gz.resolve()), "sha256": c_gz1[0]["sha256"]}]
        out_gz2 = self.root / "out_gz2.fq"
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            ont_mod.restore_fastq(sel, manual_gz, out_gz2, cache_gz)
        self.assertIn("\n+\n" + ("!" * len(unique_prefix)) + "\n", out_gz2.read_text())

        # Per-block authentication: mutating a byte inside .qblocks.bin while forging bin_stat still fails closed!
        bin_files = sorted(cache_gz.glob("*.qblocks.bin"))
        self.assertEqual(len(bin_files), 2)
        newest_bin = max(bin_files, key=lambda p: p.stat().st_mtime_ns)
        newest_json = Path(str(newest_bin).replace(".qblocks.bin", ".qblocks.json"))
        raw_bin = bytearray(newest_bin.read_bytes())
        raw_bin[-1] ^= 0xFF
        newest_bin.write_bytes(bytes(raw_bin))
        rec_j = json.loads(newest_json.read_text())
        rec_j["bin_stat"] = ont_mod.file_stat_identity(newest_bin)
        newest_json.write_text(json.dumps(rec_j))
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            with self.assertRaisesRegex(ValueError, "ONT quality cache changed"):
                ont_mod.restore_fastq(sel, manual_gz, self.root / "out_gz_bad.fq", cache_gz)

    def test_p1_5_working_filter_bitset_plain_spill_and_corrupt_fai_fallback(self):
        wf = self.root / "wf.fa"
        wf.write_text(">cgat_abc_1_2\nAAAA\n>cgat_abc_1_05\nCCCC\n>cgat_abc_1_10\nGGGG\n")
        # Write a corrupt/truncated sibling .fai with newer mtime -> must fall back to scanning wf.fa!
        fai = Path(str(wf) + ".fai")
        fai.write_text("cgat_abc_1_2\t4\t14\t4\t5\n")  # missing records 05 and 10 -> EOF mismatch!
        contract = [{"path": str(self.root / "dummy.fq.gz"), "sha256": "a" * 64, "id_prefix": "cgat_abc"}]
        staging = self.root / "stage_f"
        staging.mkdir()
        flt = ont_mod._WorkingFastaFilter(wf, contract, staging)
        try:
            self.assertTrue(flt.has_ordinal(1, 2))
            self.assertFalse(flt.has_ordinal(1, 5))  # non-canonical 05 rejected!
            self.assertTrue(flt.has_ordinal(1, 10))  # recovered from wf.fa despite truncated .fai!
            self.assertEqual(flt.max_ordinal(1), 10)
            self.assertLessEqual(len(flt.bitsets[1]), 4)
        finally:
            flt.close()

        # Plain-ID disk SQLite spill when exceeding _PLAIN_KEEP_MEM_LIMIT
        wf_plain = self.root / "wf_spill.fa"
        wf_plain.write_text("".join(f">plain_{i}\nACGT\n" for i in range(10)))
        plain_contract = [{"path": str(self.root / "dummy2.fq.gz"), "sha256": "b" * 64}]
        with patch.object(ont_mod, "_PLAIN_KEEP_MEM_LIMIT", 3):
            flt2 = ont_mod._WorkingFastaFilter(wf_plain, plain_contract, staging)
            try:
                self.assertIsNone(flt2._plain_mem)
                self.assertIsNotNone(flt2._plain_conn)
                self.assertTrue(flt2.has_plain(b"plain_0"))
                self.assertTrue(flt2.has_plain(b"plain_9"))
                self.assertFalse(flt2.has_plain(b"plain_99"))
            finally:
                flt2.close()

    def test_p2_1_symlinked_cache_dir_lock_and_receipt_rejected(self):
        fq = self.root / "s.fq.gz"
        with gzip.open(fq, "wt") as fh:
            fh.write("@r1\nACGT\n+\nIIII\n")
        sel = self.root / "sel.fa"
        sel.write_text(">r1\nACGT\n")
        real_dir = self.root / "real_cache"
        real_dir.mkdir()
        link_dir = self.root / "link_cache"
        link_dir.symlink_to(real_dir)
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            with self.assertRaisesRegex(ValueError, "symlink"):
                ont_mod.restore_fastq(sel, ont_mod.source_contract(fq), self.root / "o.fq", link_dir)
        with patch.dict(os.environ, {"DEGAP_ONT_QUALITY_CACHE": str(link_dir)}):
            with self.assertRaisesRegex(ValueError, "symlink"):
                ont_mod.resolve_quality_cache_dir(NS(out=str(self.root)))

        # Symlinked receipt inside real cache dir must fail closed
        c_dir = self.root / "real_cache2"
        c_dir.mkdir()
        contract = ont_mod.source_contract(fq)
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            ont_mod.restore_fastq(sel, contract, self.root / "o1.fq", c_dir)
        receipt = next(c_dir.glob("*.qblocks.json"))
        moved = self.root / "moved_receipt.json"
        receipt.rename(moved)
        receipt.symlink_to(moved)
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            with self.assertRaisesRegex(ValueError, "ONT quality cache changed"):
                ont_mod.restore_fastq(sel, contract, self.root / "o2.fq", c_dir)

    def test_p2_2_reclaims_only_same_identity_staging_leftovers(self):
        fq = self.root / "st.fq.gz"
        with gzip.open(fq, "wt") as fh:
            fh.write("@r1\nACGT\n+\nIIII\n")
        sel = self.root / "sel.fa"
        sel.write_text(">r1\nACGT\n")
        cache = self.root / "cache_stage"
        cache.mkdir()
        contract = ont_mod.source_contract(fq)
        source_stats = [ont_mod.file_stat_identity(s["path"]) for s in contract]
        identity = ont_mod.fingerprint({"schema": 5, "mode": "qblocks", "sources": contract, "source_stats": source_stats})
        own_stale = cache / f".staging-{identity}"
        own_stale.mkdir()
        (own_stale / "half_written.bin").write_bytes(b"corrupt")
        other_active = cache / ".staging-ffffffffffffffffffffffffffffffff"
        other_active.mkdir()
        (other_active / "active.bin").write_bytes(b"keep-me")

        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            ont_mod.restore_fastq(sel, contract, self.root / "out.fq", cache)
        self.assertFalse(own_stale.exists())
        self.assertTrue((other_active / "active.bin").is_file())

    def test_p2_3_consistent_empty_member_handling_across_all_backends(self):
        empty_plain = self.root / "empty.fq"
        empty_plain.write_text("")
        nonempty_plain = self.root / "nonempty.fq"
        nonempty_plain.write_text("@r2\nACGT\n+\nIIII\n")
        empty_gz = self.root / "empty.fq.gz"
        with gzip.open(empty_gz, "wt") as fh:
            fh.write("")
        nonempty_gz = self.root / "nonempty.fq.gz"
        with gzip.open(nonempty_gz, "wt") as fh:
            fh.write("@r2\nACGT\n+\nIIII\n")
        sel = self.root / "sel_e.fa"
        sel.write_text(">cgat_e_2_1\nACGT\n")

        # Empty first member MUST NOT renumber second member (input_index stays 2) across small, offset, qblocks, mixed!
        for label, pair, limit in [
            ("small_plain", [empty_plain, nonempty_plain], 64 * 1024 * 1024),
            ("offset_plain", [empty_plain, nonempty_plain], 0),
            ("qblocks_gz", [empty_gz, nonempty_gz], 0),
            ("qblocks_mixed", [empty_plain, nonempty_gz], 0),
        ]:
            contract = [dict(c, id_prefix="cgat_e") for c in ont_mod.source_contract(pair)]
            out_fq = self.root / f"out_{label}.fq"
            with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", limit):
                ont_mod.restore_fastq(sel, contract, out_fq, self.root / f"c_{label}")
            self.assertEqual(out_fq.read_text(), "@cgat_e_2_1\nACGT\n+\nIIII\n", label)

        # All-empty sources MUST fail closed across all backends!
        for label, pair, limit in [
            ("all_empty_small", [empty_plain, empty_plain], 64 * 1024 * 1024),
            ("all_empty_offset", [empty_plain], 0),
            ("all_empty_qblocks", [empty_gz], 0),
        ]:
            contract = ont_mod.source_contract(pair)
            with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", limit):
                with self.assertRaisesRegex(ValueError, "empty"):
                    ont_mod.restore_fastq(sel, contract, self.root / f"e_{label}.fq", self.root / f"ce_{label}")

    def test_p2_4_bgz_fastq_supported_in_degap_preprocessing_and_quality_restore(self):
        bgz = self.root / "reads.fq.bgz"
        with gzip.open(bgz, "wt") as fh:
            fh.write("@r1\nACGTACGT\n+\nIIIIIIII\n")
        fa = self.root / "ext_ont.fa"
        fa.write_text(">r1\nACGTACGT\n")
        baseline = self.root / "genome_bgz.fa"
        baseline.write_text(">chr1\n" + "A" * 100 + "\n")
        out_dir = self.root / "bgz_out"
        out_dir.mkdir()
        from ReadStore import fasta_stats
        st_info = fasta_stats(fa, directory=out_dir)
        (out_dir / "ONT.reads.stat").write_text(
            f"Number\t{st_info['Number']}\nTolalLenth\t{st_info['TolalLenth']}\n"
            f"MaxLength\t{st_info['MaxLength']}\nMeanLength\t{st_info['MeanLength']}\n"
            f"SeedLength\t{st_info['SeedLength']}\n"
        )
        fake_seqkit = self.root / "fake_seqkit_bgz"
        fake_seqkit.write_text("#!/bin/sh\nexit 99\n")
        fake_seqkit.chmod(0o755)
        real_which = __import__("shutil").which
        argv = [
            "DEGAP.py", "--mode", "telseeker", "-o", str(out_dir),
            "--genome", str(baseline), "--motif", "TTTAGGG", "-e", "chr1.R",
            "--ont", str(bgz),
            "--prepared-ont-fasta", str(fa),
            "--read-subtraction", "off",
            "--kmer-mode", "off",
            "--remove", "3",
        ]
        with patch.object(sys, "argv", argv), patch(
            "PreparedReads.shutil.which",
            side_effect=lambda cmd, *a, **kw: str(fake_seqkit) if cmd == "seqkit" else real_which(cmd, *a, **kw),
        ), patch("TelSeeker.TelSeeker") as mock_runner:
            mock_runner.return_value.run.return_value = "skipped"
            runpy.run_path(str(BIN / "DEGAP.py"))
        mock_runner.assert_called_once()
        self.assertTrue((out_dir / "processed_reads" / "ont_reads.fa").exists())
        out_fq = self.root / "bgz_restored.fq"
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            ont_mod.restore_fastq(fa, ont_mod.source_contract(bgz), out_fq, self.root / "c_bgz")
        self.assertEqual(out_fq.read_text(), "@r1\nACGTACGT\n+\nIIIIIIII\n")


class Round3ReviewFixTests(unittest.TestCase):
    """Regression tests closing ALL Round 2 independent-review P1 & P2 findings on DEGAP."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_r3_p1_1_mixed_prefixed_and_plain_duplicate_parity_full_hit_miss_both_orders(self):
        # Test BOTH file orders: [prefixed, plain] (collision on X_1_1) and [plain, prefixed] (collision on X_2_1).
        for order_name, prefixed_first in (("prefixed_then_plain", True), ("plain_then_prefixed", False)):
            dup_id = "X_1_1" if prefixed_first else "X_2_1"
            pref_gz = self.root / f"{order_name}_pref.fq.gz"
            plain_gz = self.root / f"{order_name}_plain.fq.gz"
            with gzip.open(pref_gz, "wt") as fh:
                fh.write("@orig1\nACGT\n+\nIIII\n@orig2\nGGGG\n+\nHHHH\n")
            with gzip.open(plain_gz, "wt") as fh:
                fh.write(f"@keep_plain\nTTTT\n+\nHHHH\n@{dup_id}\nACGT\n+\n!!!!\n")

            if prefixed_first:
                c_pref, c_plain = ont_mod.source_contract([pref_gz, plain_gz])
                c_pref["id_prefix"] = "X"
                contract = [c_pref, c_plain]
            else:
                c_plain, c_pref = ont_mod.source_contract([plain_gz, pref_gz])
                c_pref["id_prefix"] = "X"
                contract = [c_plain, c_pref]

            sel = self.root / f"{order_name}_sel.fa"
            sel.write_text(f">{dup_id}\nACGT\n")
            wf_hit = self.root / f"{order_name}_wf_hit.fa"
            wf_hit.write_text(f">{dup_id}\nACGT\n>keep_plain\nTTTT\n")
            wf_miss = self.root / f"{order_name}_wf_miss.fa"
            wf_miss.write_text(">keep_plain\nTTTT\n")

            # (1) Full index (small SQLite)
            with self.assertRaisesRegex(ValueError, "Duplicate ONT read ID", msg=f"{order_name}:full_sqlite"):
                ont_mod.restore_fastq(sel, contract, self.root / f"{order_name}_out_full.fq", self.root / f"{order_name}_c_full")

            # (2) Full qblocks (no working_fasta)
            with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
                with self.assertRaisesRegex(ValueError, "Duplicate ONT read ID", msg=f"{order_name}:qblocks_full"):
                    ont_mod.restore_fastq(sel, contract, self.root / f"{order_name}_out_qfull.fq", self.root / f"{order_name}_c_qfull")

            # (3) Subset HIT (working_fasta contains the colliding ID)
            with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
                with self.assertRaisesRegex(ValueError, "Duplicate ONT read ID", msg=f"{order_name}:subset_hit"):
                    ont_mod.restore_fastq(
                        sel, contract, self.root / f"{order_name}_out_hit.fq", self.root / f"{order_name}_c_hit",
                        working_fasta=wf_hit,
                    )

            # (4) Subset MISS (working_fasta omits the colliding ID; fallback streaming runs)
            with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
                with self.assertRaisesRegex(ValueError, "Duplicate ONT read ID", msg=f"{order_name}:subset_miss"):
                    ont_mod.restore_fastq(
                        sel, contract, self.root / f"{order_name}_out_miss.fq", self.root / f"{order_name}_c_miss",
                        working_fasta=wf_miss,
                    )

    def test_r3_p1_2_parts_cache_rejects_same_size_changed_pool_and_legacy_stat_v1(self):
        from FamilyTools import fast_file_fingerprint, full_stat_fingerprint
        conv_dir = self.root / "conv_r3p12"
        conv_dir.mkdir()
        raw = self.root / "raw_r3p12.fa"
        seq_a = "ACGT" * 280_000  # 1.12 MiB
        seq_b = "TGCA" * 280_000  # same length, different bases
        raw.write_text(f">r1\n{seq_a}\n")
        binding = {
            "recipe": "cgat.reads-to-fasta.v2",
            "id_recipe": "cgat_<binding16>_<input_index>_<record_index>",
            "inputs": [{"path": str(raw.resolve()), "sha256": content_hash(raw)}],
        }
        key = hashlib.sha256(json.dumps(binding, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        fa = conv_dir / f"reads_{key[:16]}.fa"
        fa.write_text(f">cgat_{key[:16]}_1_1\n{seq_a}\n")
        fai = conv_dir / (fa.name + ".fai")
        fai.write_text(f"cgat_{key[:16]}_1_1\t{len(seq_a)}\t27\t{len(seq_a)}\t{len(seq_a) + 1}\n")
        ids_gz = conv_dir / "read_ids.tsv.gz"
        with gzip.open(ids_gz, "wt") as fh:
            fh.write("converted_id\tinput_index\trecord_index\toriginal_id\n")
        manifest = conv_dir / "conversion.json"
        st_raw = raw.stat()
        st_fa = fa.stat()
        manifest.write_text(json.dumps({
            "schema": "cgat.refinement-reads",
            "schema_version": 1,
            "binding": binding,
            "reads": 1,
            "bases": len(seq_a),
            "input_stats": {str(raw.resolve()): {"size": st_raw.st_size, "mtime_ns": st_raw.st_mtime_ns}},
            "output_stats": {fa.name: {"size": st_fa.st_size, "mtime_ns": st_fa.st_mtime_ns}},
            "outputs": {fa.name: content_hash(fa), fai.name: content_hash(fai), "read_ids.tsv.gz": content_hash(ids_gz)},
        }))
        parts_dir = conv_dir / "degap-parts-v1"
        parts_dir.mkdir()
        chunk = parts_dir / "chunk-00000001.fa"
        chunk.write_bytes(fa.read_bytes())
        parts_json = parts_dir / "parts.json"
        valid_v2 = {
            "schema": "cgat.degap-parts.v1",
            "size": 100000,
            "conversion_sha256": content_hash(manifest),
            "digest_mode": "stat-v2",
            "pool_sha256": content_hash(fa),
            "pool_stat": ont_mod.file_stat_identity(fa),
            "total_bytes": fa.stat().st_size,
            "outputs": {chunk.name: full_stat_fingerprint(chunk)},
            "sha256_outputs": {chunk.name: content_hash(chunk)},
        }
        parts_json.write_text(json.dumps(valid_v2))
        out_dir = self.root / "out_r3p12"

        # Baseline valid hit succeeds.
        info = validate_external("ont", [raw], fa, parts_dir, out_dir, manifest)
        self.assertEqual(info["parts"], str(parts_dir.resolve()))

        # Cross-node distributed filesystem st_dev drift (identical content SHA-256) MUST succeed via full SHA-256 fallback!
        drifted_v2 = dict(valid_v2)
        drifted_v2["pool_stat"] = dict(valid_v2["pool_stat"], dev=valid_v2["pool_stat"]["dev"] + 7)
        drifted_v2["outputs"] = {chunk.name: "0" * 64}
        parts_json.write_text(json.dumps(drifted_v2))
        info_drift = validate_external("ont", [raw], fa, parts_dir, out_dir, manifest)
        self.assertEqual(info_drift["parts"], str(parts_dir.resolve()))
        parts_json.write_text(json.dumps(valid_v2))

        # (a) Same-size, same-mtime changed-bases effective FASTA MUST fail closed!
        fa_repl = conv_dir / "repl.fa"
        fa_repl.write_text(f">cgat_{key[:16]}_1_1\n{seq_b}\n")
        os.utime(fa_repl, ns=(st_fa.st_atime_ns, st_fa.st_mtime_ns))
        os.replace(fa_repl, fa)
        self.assertEqual(fa.stat().st_size, st_fa.st_size)
        self.assertEqual(fa.stat().st_mtime_ns, st_fa.st_mtime_ns)
        with self.assertRaisesRegex(ValueError, "Invalid or changed prepared FASTA parts"):
            validate_external("ont", [raw], fa, parts_dir, out_dir, manifest)

        # Restore original fa and verify legacy >= 1 MiB stat-v1 receipt (no digest_mode) fails closed!
        fa_orig = conv_dir / "orig.fa"
        fa_orig.write_bytes(chunk.read_bytes())
        os.utime(fa_orig, ns=(st_fa.st_atime_ns, st_fa.st_mtime_ns))
        os.replace(fa_orig, fa)
        legacy_stat_v1 = {
            "schema": "cgat.degap-parts.v1",
            "size": 100000,
            "conversion_sha256": content_hash(manifest),
            "outputs": {chunk.name: fast_file_fingerprint(chunk)},
        }
        parts_json.write_text(json.dumps(legacy_stat_v1))
        with self.assertRaisesRegex(ValueError, "Invalid or changed prepared FASTA parts"):
            validate_external("ont", [raw], fa, parts_dir, out_dir, manifest)

    def test_r3_p1_3_family_context_invalidates_on_same_size_same_mtime_ont_quality_change_and_rejects_stage_reuse(self):
        import FamilyGap
        import FamilyRound
        from ExtensionFamilies import fingerprint

        work = self.root / "fam_r3p13"
        (work / "processed_reads").mkdir(parents=True)
        ont_fq = self.root / "big_ont.fq"
        seq = "ACGT" * 300_000  # 1.2 MiB sequence -> > 2.4 MiB FASTQ
        ont_fq.write_text(f"@r1\n{seq}\n+\n" + ("I" * len(seq)) + "\n")
        orig_st = ont_fq.stat()
        self.assertGreater(orig_st.st_size, 1024 * 1024)

        working_fa = work / "processed_reads" / "ont_reads.fa"
        working_fa.write_text(f">cgat_test_1_1\n{seq}\n")
        (work / "processed_reads" / "manifest.json").write_text(json.dumps({"normalized_ids": {"ont": "cgat_test"}}))

        def _make_base():
            return NS(
                out=str(work),
                data_type="ont",
                ont_reads=[str(ont_fq)],
                original_ont_reads=[str(ont_fq)],
                original_reads_info={"original_ont": [str(ont_fq)]},
                reads_info={"original_ont": [str(ont_fq)], "working_ont": str(working_fa)},
                kmer_filter=False,
                seedLen=500, hifiSeedLen=500, ontSeedLen=500, edge=500, thread=1,
                kmer_size=21, kmer_num=5, filterDepthHifi=1, filterDepthOnt=1,
                allow_terminal_backoff=True,
            )

        overlap_contract = {"tool": "mummer", "edge": 500}
        b1 = _make_base()
        ctx1 = FamilyGap.prepare_context(b1, overlap_contract)
        self.assertIsNotNone(ctx1.get("ont_quality_sources"))
        self.assertEqual(ctx1["ont_quality_sources"][0]["id_prefix"], "cgat_test")
        self.assertIn("stat", ctx1["ont_quality_sources"][0])

        # Persist a completed assembler stage under ctx1.
        sr1 = FamilyRound.SingleRound(b1, context=ctx1)
        round_dir = work / "round_0"
        round_dir.mkdir()
        id1 = fingerprint({"context": sr1.context, "stage": "assembler"})
        sr1._stage(round_dir, "assembler", id1, lambda d: ((d / "asm.fa").write_text(">c1\nACGT\n") and None) or {"ok": True})

        # Same-size, same-mtime quality replacement (I -> !), identical working FASTA!
        repl = self.root / "big_ont_repl.fq"
        repl.write_text(f"@r1\n{seq}\n+\n" + ("!" * len(seq)) + "\n")
        os.utime(repl, ns=(orig_st.st_atime_ns, orig_st.st_mtime_ns))
        os.replace(repl, ont_fq)
        self.assertEqual(ont_fq.stat().st_size, orig_st.st_size)
        self.assertEqual(ont_fq.stat().st_mtime_ns, orig_st.st_mtime_ns)

        b2 = _make_base()
        ctx2 = FamilyGap.prepare_context(b2, overlap_contract)
        self.assertNotEqual(ctx1["ont_quality_sources"], ctx2["ont_quality_sources"])
        self.assertNotEqual(fingerprint(ctx1), fingerprint(ctx2))

        sr2 = FamilyRound.SingleRound(b2, context=ctx2)
        id2 = fingerprint({"context": sr2.context, "stage": "assembler"})
        self.assertNotEqual(id1, id2)
        with self.assertRaisesRegex(ValueError, "Stage inputs changed"):
            sr2._stage(round_dir, "assembler", id2, lambda _d: {"ok": "should_not_run"})

    def test_r3_p1_4_published_cache_files_0600_and_new_dirs_0700_under_022_umask(self):
        import stat as stat_mod
        old_umask = os.umask(0o022)
        try:
            fq_plain = self.root / "perm.fq"
            fq_plain.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n")
            fq_plain.chmod(0o600)
            fq_gz = self.root / "perm.fq.gz"
            with gzip.open(fq_gz, "wt") as fh:
                fh.write("@r1\nACGTACGT\n+\nIIIIIIII\n")
            fq_gz.chmod(0o600)
            sel = self.root / "sel_perm.fa"
            sel.write_text(">r1\nACGTACGT\n")

            cases = [
                ("small_sqlite", fq_plain, 64 * 1024 * 1024),
                ("offset_sqlite", fq_plain, 0),
                ("qblocks_gz", fq_gz, 0),
            ]
            for label, src, limit in cases:
                cache_dir = self.root / f"new_cache_{label}" / "nested"
                out_fq = self.root / f"out_{label}.fq"
                with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", limit):
                    ont_mod.restore_fastq(sel, ont_mod.source_contract(src), out_fq, cache_dir)
                # Newly created directories must be 0700.
                self.assertEqual(stat_mod.S_IMODE(cache_dir.stat().st_mode), 0o700, label)
                self.assertEqual(stat_mod.S_IMODE(cache_dir.parent.stat().st_mode), 0o700, label)
                # Every published file in cache_dir (bin, sqlite, json, lock) must be 0600.
                published = [p for p in cache_dir.iterdir() if p.is_file()]
                self.assertTrue(published, label)
                for item in published:
                    self.assertEqual(stat_mod.S_IMODE(item.stat().st_mode), 0o600, f"{label}:{item.name}")
                self.assertEqual(stat_mod.S_IMODE(out_fq.stat().st_mode), 0o600, f"{label}:out_fq")
        finally:
            os.umask(old_umask)

    def test_r3_p2_1_sparse_ordinal_suffix_bounded_memory_and_exact_match(self):
        wf = self.root / "sparse_wf.fa"
        wf.write_text(">cgat_X_1_1\nAAAA\n>cgat_X_1_80000000000\nCCCC\n")
        contract = [{"path": str(self.root / "d.fq.gz"), "sha256": "a" * 64, "id_prefix": "cgat_X"}]
        staging = self.root / "stage_sparse"
        staging.mkdir()
        flt = ont_mod._WorkingFastaFilter(wf, contract, staging)
        try:
            # Must allocate at most 2 pages (16 KiB) — NEVER 10 GB!
            self.assertLessEqual(flt.allocated_bitset_bytes(), 2 * ont_mod._BITSET_PAGE_BYTES)
            self.assertTrue(flt.has_ordinal(1, 1))
            self.assertTrue(flt.has_ordinal(1, 80_000_000_000))
            self.assertFalse(flt.has_ordinal(1, 79_999_999_999))
            self.assertFalse(flt.has_ordinal(1, 2))
            self.assertEqual(flt.max_ordinal(1), 80_000_000_000)
        finally:
            flt.close()

        # Also test SQLite spill when distinct pages exceed _MAX_BITSET_PAGES.
        wf_many = self.root / "sparse_many.fa"
        ords = [1, 100_000, 200_000, 300_000, 80_000_000_000]
        wf_many.write_text("".join(f">cgat_X_1_{o}\nACGT\n" for o in ords))
        with patch.object(ont_mod, "_MAX_BITSET_PAGES", 2):
            flt2 = ont_mod._WorkingFastaFilter(wf_many, contract, staging)
            try:
                self.assertLessEqual(flt2.allocated_bitset_bytes(), 2 * ont_mod._BITSET_PAGE_BYTES)
                self.assertIsNotNone(flt2._ord_conn)
                for o in ords:
                    self.assertTrue(flt2.has_ordinal(1, o), o)
                self.assertFalse(flt2.has_ordinal(1, 150_000))
            finally:
                flt2.close()

    def test_r3_p2_2_cli_and_env_plumbing_rejects_symlinked_ancestor_cache(self):
        import subprocess as sp
        real_parent = self.root / "real_parent"
        (real_parent / "sub").mkdir(parents=True)
        link_parent = self.root / "link_parent"
        link_parent.symlink_to(real_parent)
        redirected_cache = link_parent / "sub" / "cache"
        traversal_cache = str(link_parent) + "/../real_parent/cache"

        # (a) DEGAP.py CLI --ont-quality-cache rejects symlinked ancestor!
        g_fa = self.root / "p22_g.fa"
        g_fa.write_text(">chr1\n" + "A" * 100 + "\n")
        fq = self.root / "p22.fq.gz"
        with gzip.open(fq, "wt") as fh:
            fh.write("@r1\nACGT\n+\nIIII\n")
        proc = sp.run(
            [
                sys.executable, str(BIN / "DEGAP.py"),
                "--mode", "telseeker",
                "-o", str(self.root / "degap_p22_out"),
                "--genome", str(g_fa),
                "--motif", "TTTAGGG",
                "-e", "chr1.R",
                "--ont", str(fq),
                "--ont-quality-cache", str(redirected_cache),
            ],
            capture_output=True, text=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("symlink", (proc.stderr + proc.stdout).lower())

        # (b) TelSeekerPart2.prepare_base_object rejects DEGAP_ONT_QUALITY_CACHE through symlinked ancestor!
        import TelSeekerPart2
        with patch.dict(os.environ, {"DEGAP_ONT_QUALITY_CACHE": str(redirected_cache)}):
            with self.assertRaisesRegex(ValueError, "symlink"):
                TelSeekerPart2.prepare_base_object(
                    "chr1.R", self.root / "ts_work", self.root / "ts_out",
                    g_fa, "TTTAGGG", [], [], {}, 1,
                )

        # (c) AutoGapfillerPart3.JobExecutor._worker_env rejects symlinked ancestor!
        import AutoGapfillerPart3
        ex = AutoGapfillerPart3.JobExecutor.__new__(AutoGapfillerPart3.JobExecutor)
        ex.runtime_dir = None
        ex.main_output_dir = self.root / "ag_out"
        ex.job_config = {"degap_params": {"ont_quality_cache": str(redirected_cache)}}
        with self.assertRaisesRegex(ValueError, "symlink"):
            ex._worker_env()

        # (d) Direct ONTAssemblyReads rejects both ancestor symlink and symlink/.. traversal!
        sel = self.root / "p22_sel.fa"
        sel.write_text(">r1\nACGT\n")
        for bad in (redirected_cache, traversal_cache):
            with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
                with self.assertRaisesRegex(ValueError, "symlink"):
                    ont_mod.restore_fastq(sel, ont_mod.source_contract(fq), self.root / "o.fq", bad)

    def test_r3_p2_3_late_kill_between_replace_and_receipt_unlinks_orphan_before_rebuild(self):
        fq_gz = self.root / "kill.fq.gz"
        with gzip.open(fq_gz, "wt") as fh:
            fh.write("@r1\nACGTACGT\n+\nIIIIIIII\n")
        sel = self.root / "kill_sel.fa"
        sel.write_text(">r1\nACGTACGT\n")
        cache = self.root / "kill_cache"
        cache.mkdir(mode=0o700)
        contract = ont_mod.source_contract(fq_gz)
        source_stats = [ont_mod.file_stat_identity(s["path"]) for s in contract]
        identity = ont_mod.fingerprint({"schema": 5, "mode": "qblocks", "sources": contract, "source_stats": source_stats})
        orphan_bin = cache / f"{identity}.qblocks.bin"
        orphan_db = cache / f"{identity}.qblocks.sqlite"
        # Simulate kill right after os.replace(tmp_bin, bin_path) and BEFORE writing receipt!
        orphan_bin.write_bytes(b"ORPHAN_BIN_DATA" * 100)
        orphan_db.write_bytes(b"ORPHAN_DB_DATA" * 100)

        seen_before_staging = {}
        real_open_staging = ont_mod._open_staging_dir

        def spy_open_staging(dir_fd, cache_dir, ident):
            seen_before_staging["bin_exists"] = orphan_bin.exists()
            seen_before_staging["db_exists"] = orphan_db.exists()
            return real_open_staging(dir_fd, cache_dir, ident)

        out_fq = self.root / "kill_out.fq"
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0), patch.object(ont_mod, "_open_staging_dir", side_effect=spy_open_staging):
            ont_mod.restore_fastq(sel, contract, out_fq, cache)
        self.assertEqual(seen_before_staging, {"bin_exists": False, "db_exists": False})
        self.assertEqual(out_fq.read_text(), "@r1\nACGTACGT\n+\nIIIIIIII\n")
        self.assertTrue((cache / f"{identity}.qblocks.json").is_file())

    def test_r3_p2_4_full_index_sqlite_large_db_same_size_mtime_tamper_fails_closed(self):
        # Build a <= 64 MiB source whose compressed full-index SQLite DB is >= 1 MiB (exceeds stat-v1 threshold).
        import random
        rng = random.Random(42)
        alphabet = "ACGT"
        quals = "!#$%&'()*+,-./0123456789:;<=>?@ABCDEFGHI"
        fq = self.root / "large_small_backend.fq"
        with fq.open("w") as fh:
            for i in range(600):
                s = "".join(rng.choices(alphabet, k=2000))
                q = "".join(rng.choices(quals, k=2000))
                fh.write(f"@r{i}\n{s}\n+\n{q}\n")
        # Extract r0 for selection
        with fq.open("r") as fh:
            h0 = fh.readline().strip()[1:]
            s0 = fh.readline().strip()
            fh.readline()
            q0 = fh.readline().strip()
        sel = self.root / "sel_r0.fa"
        sel.write_text(f">{h0}\n{s0}\n")
        cache = self.root / "cache_p24"
        contract = ont_mod.source_contract(fq)
        out1 = self.root / "out1.fq"
        ont_mod.restore_fastq(sel, contract, out1, cache)
        self.assertEqual(out1.read_text(), f"@{h0}\n{s0}\n+\n{q0}\n")

        db_file = next(cache.glob("*.sqlite"))
        json_file = next(cache.glob("*.json"))
        self.assertGreaterEqual(db_file.stat().st_size, 1024 * 1024)
        orig_st = db_file.stat()

        # Tamper a byte in the >= 1 MiB SQLite DB at same size and restored mtime_ns!
        data = bytearray(db_file.read_bytes())
        data[-1] ^= 0xFF
        tmp_tamper = self.root / "tampered.sqlite"
        tmp_tamper.write_bytes(bytes(data))
        tmp_tamper.chmod(0o600)
        os.utime(tmp_tamper, ns=(orig_st.st_atime_ns, orig_st.st_mtime_ns))
        os.replace(tmp_tamper, db_file)
        self.assertEqual(db_file.stat().st_size, orig_st.st_size)
        self.assertEqual(db_file.stat().st_mtime_ns, orig_st.st_mtime_ns)

        # (a) Fails closed on db_stat + true db_sha256!
        with self.assertRaisesRegex(ValueError, "ONT quality cache changed"):
            ont_mod.restore_fastq(sel, contract, self.root / "out_bad.fq", cache)
        with self.assertRaisesRegex(ValueError, "ONT quality cache changed"):
            ont_mod._quality_index(contract, cache)

        # (b) Even if db_stat in receipt is forged to match the tampered DB, true db_sha256 still fails closed!
        rec = json.loads(json_file.read_text())
        rec["db_stat"] = ont_mod.file_stat_identity(db_file)
        json_file.write_text(json.dumps(rec))
        with self.assertRaisesRegex(ValueError, "ONT quality cache changed"):
            ont_mod.restore_fastq(sel, contract, self.root / "out_bad2.fq", cache)

    def test_r3_p2_6_offset_lookup_pins_raw_fastq_fd_across_seeks_on_rotation(self):
        fq = self.root / "rot.fq"
        fq.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n")
        orig_st = fq.stat()
        sel = self.root / "rot_sel.fa"
        sel.write_text(">r1\nACGTACGT\n")
        cache = self.root / "rot_cache"
        contract = ont_mod.source_contract(fq)
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0):
            ont_mod.restore_fastq(sel, contract, self.root / "rot_warm.fq", cache)

        # Rotate the raw FASTQ with same size, same header/bases, different qualities, preserved mtime
        # right after SQLite index query completes and before raw FASTQ seek!
        real_connect = ont_mod._connect_sqlite_ro_pinned
        rotated = [False]

        @__import__("contextlib").contextmanager
        def rotating_connect(*args, **kwargs):
            with real_connect(*args, **kwargs) as conn:
                yield conn
            if not rotated[0]:
                rotated[0] = True
                repl = self.root / "rot_repl.fq"
                repl.write_text("@r1\nACGTACGT\n+\n!!!!!!!!\n")
                os.utime(repl, ns=(orig_st.st_atime_ns, orig_st.st_mtime_ns))
                os.replace(repl, fq)

        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0), patch.object(ont_mod, "_connect_sqlite_ro_pinned", side_effect=rotating_connect):
            with self.assertRaisesRegex(ValueError, "Original ONT FASTQ changed"):
                ont_mod.restore_fastq(sel, contract, self.root / "rot_fail.fq", cache)
        self.assertTrue(rotated[0])

    def test_r3_p2_7_interior_omitted_fai_still_packs_all_reads_in_qblocks_zero_misses(self):
        fq_gz = self.root / "fai_test.fq.gz"
        with gzip.open(fq_gz, "wt") as fh:
            fh.write("@r1\nAAAA\n+\nIIII\n@r2\nCCCC\n+\nHHHH\n@r3\nGGGG\n+\nJJJJ\n")
        wf = self.root / "fai_wf.fa"
        wf.write_text(">r1\nAAAA\n>r2\nCCCC\n>r3\nGGGG\n")
        # Construct a plausible .fai with REAL first row (r1) and REAL last row (r3) matching EOF geometry,
        # while silently omitting the interior row (r2)!
        fai = Path(str(wf) + ".fai")
        fai.write_text("r1\t4\t4\t4\t5\nr3\t4\t22\t4\t5\n")
        # Sanity check that r3 offset 22 + 5 == 27 == wf size!
        self.assertEqual(wf.stat().st_size, 27)

        sel = self.root / "sel_r2.fa"
        sel.write_text(">r2\nCCCC\n")
        out_fq = self.root / "out_r2.fq"
        with patch.object(ont_mod, "FULL_INDEX_MAX_BYTES", 0), patch.object(
            ont_mod, "_stream_missing_reads", side_effect=AssertionError("interior read must be packed in qblocks!")
        ):
            ont_mod.restore_fastq(sel, ont_mod.source_contract(fq_gz), out_fq, self.root / "c_fai", working_fasta=wf)
        self.assertEqual(out_fq.read_text(), "@r2\nCCCC\n+\nHHHH\n")

        # Also stress-test _iter_working_fasta_ids across tiny chunk boundaries (1, 2, 3, 7 bytes) + CRLF + adjacent headers.
        edge_fa = self.root / "edge.fa"
        edge_fa.write_bytes(b">a desc\r\nACGT\r\n>b\n>c\nTTTT\n>d_no_nl")
        for sz in (1, 2, 3, 7, 4 * 1024 * 1024):
            self.assertEqual(list(ont_mod._iter_working_fasta_ids(edge_fa, chunk_size=sz)), [b"a", b"b", b"c", b"d_no_nl"], f"chunk_size={sz}")


if __name__ == "__main__":
    unittest.main()
