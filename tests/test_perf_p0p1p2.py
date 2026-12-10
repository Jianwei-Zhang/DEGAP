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


if __name__ == "__main__":
    unittest.main()
