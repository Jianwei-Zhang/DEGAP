from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from ExtensionFamilies import AttemptResult
from FamilyTelomere import detect_assembled_terminal_telomere, run_telomere
from TelSeekerPart2 import TelomereExtender, ConnectionChecker, finalize_chr_end_result


class TelomereFamilyTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.seed = self.root / "seed.fa"
        self.seed.write_text(">seed\nAAAA\n")
        (self.root / "telo.reads.fa").write_text(">telo\nCCCC\n")
        self.context = patch("FamilyTelomere.prepare_context", return_value={"fixture": 1})
        self.context.start()
        self.addCleanup(self.context.stop)

    def extender(self, end="R", rounds=3, length=20):
        item = TelomereExtender.__new__(TelomereExtender)
        item.chr_end = "chr." + end
        item.end_type = end
        item.work_path = self.root
        item.extension_dir = self.root / "extension"
        item.seed_file = self.seed
        item.telo_reads_file = self.root / "telo.reads.fa"
        item.base = SimpleNamespace(out=str(item.extension_dir), terminalSeq=str(self.seed))
        item.max_rounds, item.max_extension_length = rounds, length
        item.edge, item.kmer_num, item.kmer_size = 500, 10, 41
        item._check_connection = lambda work, sequence: None
        return item

    def growth(self, family, directory):
        path = directory / "extended.fa"
        current = Path(family.current.path).read_text().splitlines()[1]
        path.write_text(">extended\n" + current + "CC\n")
        return AttemptResult(str(path), ("read-" + str(family.attempts),))

    def connect(self, work, sequence):
        path = work / "linker.fa"
        path.write_text(Path(sequence).read_text())
        return {"success": True, "read_id": "telo", "linker_file": path,
                "alignment": {"identity": 99.0, "len1": 4}}

    def test_retry_does_not_promote_ITS_exposed_by_removing_original_sequence(self):
        import random
        from TandemTail import backoff_plan

        core = "".join(random.Random(531).choices("ACGT", k=8000)) + "C"
        tail = "TA" * 1500
        self.seed.write_text(">s\n" + core + tail + "\n")
        extender = self.extender(rounds=3, length=None)
        extender.motif = "TTAGGG"

        def attempt(family, directory):
            if not family.anchor_backoff:
                return AttemptResult(
                    retry_reason="terminal_anchor_backoff", retry_plan=backoff_plan(core + tail, "R", False)
                )
            p = directory / "new.fa"
            p.write_text(">v\n" + core + "TTAGGG" * 510 + "\n")
            return AttemptResult(str(p), ("fake",))

        result = run_telomere(extender, extend=attempt)
        self.assertFalse(result["success"])
        self.assertEqual(result["stop_reason"], "tandem_original_seed_protected")

    def test_single_family_no_seed_self_closure_and_correct_direction(self):
        for end, direction in (("L", "leftward"), ("R", "rightward")):
            with self.subTest(end=end):
                item = self.extender(end, rounds=1)
                item.extension_dir = self.root / end
                seen = []
                def extend(family, directory):
                    seen.append(family.direction)
                    return self.growth(family, directory)
                result = run_telomere(item, extend=extend)
                self.assertEqual(seen, [direction])
                self.assertFalse(result["success"])
                self.assertEqual(result["rounds"], 1)
                self.assertEqual(result["total_extension_length"], 2)
                self.assertEqual(result["stop_reason"], "max_rounds_reached")

    def test_terminal_round_growth_is_counted_and_can_cross_length_limit(self):
        item = self.extender(length=1)
        item._check_connection = self.connect
        result = run_telomere(item, extend=self.growth)
        self.assertTrue(result["success"])
        self.assertEqual(result["rounds"], 1)
        self.assertEqual(result["total_extension_length"], 2)
        self.assertEqual(result["stop_reason"], "telomere_connected")
        self.assertEqual(Path(result["final_seq_file"]).read_text(), ">extended\nAAAACC\n")

    def test_shortened_attempt_keeps_last_version_without_target_check(self):
        item = self.extender(rounds=3)
        def proposal(family, directory):
            if family.attempts == 1:
                return self.growth(family, directory)
            path = directory / 'shortened.fa'
            path.write_text('>shortened\nAA\n')
            return AttemptResult(str(path), ('rejected-read',))
        def check(work, sequence):
            self.assertNotEqual(Path(sequence).name, 'shortened.fa')
        item._check_connection = check
        result = run_telomere(item, extend=proposal)
        self.assertFalse(result['success'])
        self.assertEqual((result['rounds'], result['total_extension_length'], result['stop_reason']),
                         (2, 2, 'shortened_proposal'))
        self.assertEqual(Path(result['final_seq_file']).read_text(), '>extended\nAAAACC\n')
        self.assertEqual(run_telomere(item, extend=lambda *_: self.fail('unexpected retry')), result)

    def test_final_only_prunes_negative_end_scratch_not_sealed_family_evidence(self):
        from ExtensionFamilies import fingerprint, atomic_json
        from FamilyTelomere import load_telomere_result
        from OutputRetention import clean_job
        top = self.root / 'project'
        job = top / 'part2.chr.end.job/chr.R'
        job.mkdir(parents=True)
        item = self.extender(rounds=1)
        item.work_path = job
        item.extension_dir = job / 'extension'
        run_telomere(item, extend=self.growth)
        direct = dict(schema='telomere-check-v1', files={}, connection=None)
        direct['payload_sha256'] = fingerprint(direct)
        atomic_json(job/'direct.check/telomere-check.json', direct)
        for name, text in [('genome.telomere.check/need_extension_chr_end.txt', 'chr.R\n'),
                           ('part3.integration.results/check_part2_jobs.csv', 'Chr_end,Extended\nchr.R,no\n'),
                           ('visual.report/Global.report.html', '<html/>')]:
            file = top / name
            file.parent.mkdir()
            file.write_text(text)
        attempt = item.extension_dir / 'attempts/0/1'
        (attempt/'mapping').mkdir()
        (attempt/'mapping/intermediate.bam').touch()
        (attempt/'reads').symlink_to(self.root)
        clean_job(top, 1, 'telseeker')
        self.assertFalse((attempt/'mapping').exists())
        self.assertFalse((attempt/'reads').is_symlink())
        self.assertTrue(self.seed.is_file())
        self.assertTrue((item.extension_dir/'extension.summary').is_file())
        self.assertFalse(load_telomere_result(item.extension_dir)['result']['success'])

    def test_failed_attempt_counted_without_growth_or_check(self):
        item = self.extender()
        item._check_connection = lambda *a: self.fail("No sequence to check")
        result = run_telomere(item, extend=lambda *a: AttemptResult(stop_reason="no_reads"))
        self.assertFalse(result["success"])
        self.assertEqual((result["rounds"], result["total_extension_length"]), (1, 0))
        self.assertEqual(result["stop_reason"], "no_reads")

    def test_zero_budget_does_not_attempt_or_self_close(self):
        item = self.extender(rounds=0)
        result = run_telomere(item, extend=lambda *a: self.fail("Budget exhausted"))
        self.assertEqual(result["rounds"], 0)
        self.assertFalse(result["success"])

    def test_resume_reuses_terminal_receipt_and_rejects_corrupt_linker(self):
        item = self.extender()
        item._check_connection = self.connect
        result = run_telomere(item, extend=self.growth)
        again = self.extender()
        again._check_connection = lambda *a: self.fail("Detection already completed")
        restored = run_telomere(again, extend=lambda *a: self.fail("Assembly already completed"))
        self.assertEqual(result, restored)
        Path(result["connection_info"]["linker_file"]).write_text("broken")
        with self.assertRaisesRegex(ValueError, "artifact changed"):
            run_telomere(again, extend=lambda *a: self.fail("Cannot recompute corrupt evidence"))

    def test_read_history_is_retained_between_attempts(self):
        item = self.extender(rounds=2)
        seen = []
        def extend(family, directory):
            seen.append((list(family.used_reads), list(family.last_reads)))
            return self.growth(family, directory)
        run_telomere(item, extend=extend)
        self.assertEqual(seen, [([], []), (["read-1"], ["read-1"])])

    def test_tool_error_remains_pending_not_biological_stop(self):
        item = self.extender()
        def fail(*args):
            raise RuntimeError("tool failed")
        with self.assertRaisesRegex(RuntimeError, "tool failed"):
            run_telomere(item, extend=fail)
        resumed = self.extender()
        resumed._check_connection = self.connect
        result = run_telomere(resumed, extend=self.growth)
        self.assertEqual(result["rounds"], 1)
        self.assertTrue(result["success"])

    def test_report_reads_family_manifest_not_legacy_round_folders(self):
        from TelSeekerVisualizer import TelSeekerPart2LogParser
        item = self.extender(rounds=2)
        item._check_connection = self.connect
        run_telomere(item, extend=self.growth)
        data = TelSeekerPart2LogParser(self.root).parse()
        self.assertTrue(data["final_info"]["success"])
        self.assertEqual(data["final_info"]["method"], "extension")
        self.assertEqual(data["rounds"][0]["extension_length"], 2)
        self.assertTrue(data["rounds"][0]["connection_found"])
        self.assertEqual(data["config"]["max_rounds"], 2)

    def test_old_directory_rejected_unchanged(self):
        item = self.extender()
        item.extension_dir.mkdir()
        log = item.extension_dir / "extension.log"
        log.write_text("legacy")
        with self.assertRaisesRegex(ValueError, "Legacy"):
            run_telomere(item, extend=self.growth)
        self.assertEqual(list(item.extension_dir.iterdir()), [log])
        self.assertEqual(log.read_text(), "legacy")

    def test_changed_telomeric_input_rejects_resume(self):
        item = self.extender(rounds=0)
        run_telomere(item)
        item.telo_reads_file.write_text(">changed\nGGGG\n")
        with self.assertRaises(ValueError):
            run_telomere(self.extender(rounds=0))

    def test_assembled_terminal_telomere_detection_orientation_window_and_length(self):
        fa = self.root / "cand.fa"
        flank = "ACGT" * 1000  # 4000 bp non-telomeric sequence
        tel_r = "TTTAGGG" * 80  # 560 bp (>= 500 bp)
        tel_l = "CCCTAAA" * 80  # 560 bp (>= 500 bp)

        # Positive R (forward motif in outermost 2000 bp)
        fa.write_text(f">cand\n{flank}{tel_r}\n")
        hit_r = detect_assembled_terminal_telomere(fa, "R", "TTTAGGG")
        self.assertIsNotNone(hit_r)
        self.assertEqual(hit_r["max_telomere_bp"], 560)
        self.assertEqual(hit_r["expected_motif"], "TTTAGGG")

        # Positive L (RC motif in outermost 2000 bp)
        fa.write_text(f">cand\n{tel_l}{flank}\n")
        hit_l = detect_assembled_terminal_telomere(fa, "L", "TTTAGGG")
        self.assertIsNotNone(hit_l)
        self.assertEqual(hit_l["max_telomere_bp"], 560)
        self.assertEqual(hit_l["expected_motif"], "CCCTAAA")

        # Wrong strand orientation rejected on both ends
        fa.write_text(f">cand\n{flank}{tel_l}\n")
        self.assertIsNone(detect_assembled_terminal_telomere(fa, "R", "TTTAGGG"))
        fa.write_text(f">cand\n{tel_r}{flank}\n")
        self.assertIsNone(detect_assembled_terminal_telomere(fa, "L", "TTTAGGG"))

        # Short subtelomeric ITS (< 500 bp) rejected
        fa.write_text(f">cand\n{flank}{'TTTAGGG' * 15}\n")
        self.assertIsNone(detect_assembled_terminal_telomere(fa, "R", "TTTAGGG"))

        # Deep internal ITS (> 2000 bp from terminal end) rejected
        fa.write_text(f">cand\n{flank}{tel_r}{flank}\n")
        self.assertIsNone(detect_assembled_terminal_telomere(fa, "R", "TTTAGGG"))

        # Degenerate plant telomere (interspersed TTAGGG / TTTCGGG variants every 16 copies)
        # accepted at physical R and L tips, rejected on wrong strand or away from tip (>200 bp)
        deg_r = (("TTTAGGG" * 16) + "TTAGGG" + ("TTTAGGG" * 12) + "TTTCGGG") * 4
        deg_l = (("CCCTAAA" * 16) + "CCCTAA" + ("CCCTAAA" * 12) + "CCCGAAA") * 4
        fa.write_text(f">cand\n{flank}{deg_r}\n")
        hit_deg_r = detect_assembled_terminal_telomere(fa, "R", "TTTAGGG")
        self.assertIsNotNone(hit_deg_r)
        self.assertGreaterEqual(hit_deg_r["canonical_motif_bp"], 500)
        self.assertGreaterEqual(hit_deg_r["motif_density"], 0.60)

        fa.write_text(f">cand\n{deg_l}{flank}\n")
        hit_deg_l = detect_assembled_terminal_telomere(fa, "L", "TTTAGGG")
        self.assertIsNotNone(hit_deg_l)
        self.assertGreaterEqual(hit_deg_l["canonical_motif_bp"], 500)

        # Wrong strand degenerate rejected
        fa.write_text(f">cand\n{flank}{deg_l}\n")
        self.assertIsNone(detect_assembled_terminal_telomere(fa, "R", "TTTAGGG"))

        # Degenerate subtelomeric ITS >200 bp inside the 2000 bp window rejected
        fa.write_text(f">cand\n{flank}{deg_r}{'ACGT' * 100}\n")
        self.assertIsNone(detect_assembled_terminal_telomere(fa, "R", "TTTAGGG"))

    def test_assembled_telomere_stops_early_and_preserves_telo_read_priority(self):
        # Case 1: _check_connection returns None, round 1 assembles >= 500 bp oriented telomere
        item = self.extender("R", rounds=3, length=10000)
        item.extension_dir = self.root / "assembled_ext"
        item.motif = "TTTAGGG"
        item.terminal_telomere_min_bp = 500
        calls = 0

        def extend_into_tel(family, directory):
            nonlocal calls
            calls += 1
            path = directory / "extended.fa"
            current = Path(family.current.path).read_text().splitlines()[1]
            path.write_text(">extended\n" + current + "A" * 50 + ("TTTAGGG" * 80) + "\n")
            return AttemptResult(str(path), (f"read-{family.attempts}",))

        result = run_telomere(item, extend=extend_into_tel)
        self.assertEqual(calls, 1)
        self.assertTrue(result["success"])
        self.assertEqual(result["stop_reason"], "assembled_telomere_reached")
        self.assertEqual(result["connection_info"]["method"], "assembled_telomere")
        self.assertEqual(result["connection_info"]["read_id"], "assembled_telomere")
        self.assertEqual(result["connection_info"]["supporting_read_ids"], ["read-1"])
        self.assertEqual(result["connection_info"]["support_count_lower_bound"], 1)
        self.assertTrue(Path(result["connection_info"]["linker_file"]).is_file())
        self.assertTrue(finalize_chr_end_result("chr.R", self.root, result))
        self.assertIn("Connection Method: assembled_telomere", (self.root / "linker.info").read_text())

        # Case 2: telomeric read connection takes priority over assembled telomere
        item2 = self.extender("R", rounds=3, length=10000)
        item2.extension_dir = self.root / "priority_ext"
        item2.motif = "TTTAGGG"
        item2.terminal_telomere_min_bp = 500
        item2._check_connection = self.connect
        result2 = run_telomere(item2, extend=extend_into_tel)
        self.assertTrue(result2["success"])
        self.assertEqual(result2["stop_reason"], "telomere_connected")
        self.assertEqual(result2["connection_info"]["read_id"], "telo")


class TelomereAlignmentTests(unittest.TestCase):
    def test_coordinates_trim_overhangs_without_right_off_by_one(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref, qry, out = [root / name for name in ("ref.fa", "qry.fa", "out.fa")]
            checker = ConnectionChecker()
            ref.write_text(">ref\nAAAACCCC\n")
            qry.write_text(">qry\nTCCCCGGG\n")
            aln = {"qry_id": "qry", "s1": 5, "e1": 8, "s2": 2, "e2": 5,
                   "len1": 4, "identity": 100}
            self.assertTrue(checker.create_linked_sequence(ref, qry, aln, "R", out))
            self.assertEqual(out.read_text().splitlines()[1], "AAAACCCCGGG")
            ref.write_text(">ref\nCCCCGGGG\n")
            qry.write_text(">qry\nAAAACCCCT\n")
            aln.update(s1=1, e1=4, s2=5, e2=8)
            self.assertTrue(checker.create_linked_sequence(ref, qry, aln, "L", out))
            self.assertEqual(out.read_text().splitlines()[1], "AAAACCCCGGGG")

    def test_checked_missing_input_is_not_no_connection(self):
        checker = ConnectionChecker(strict_tools=True)
        with self.assertRaises(FileNotFoundError):
            checker.run_mummer_alignment(Path("/nonexistent/tel-ref"), Path("/missing/tel-qry"), Path("unused"))

    def test_family_telomere_records_active_aligner_in_context(self):
        import os
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seed = root / "seed.fa"
            seed.write_text(">seed\nAAAA\n")
            telo = root / "telo.reads.fa"
            telo.write_text(">telo\nCCCC\n")

            def make_item(subdir):
                item = TelomereExtender.__new__(TelomereExtender)
                item.chr_end = "chr.R"
                item.end_type = "R"
                item.work_path = root
                item.extension_dir = root / subdir
                item.seed_file = seed
                item.telo_reads_file = telo
                item.base = SimpleNamespace(out=str(item.extension_dir), terminalSeq=str(seed), data_type="hifi")
                item.max_rounds, item.max_extension_length = 0, 20
                item.edge, item.kmer_num, item.kmer_size = 500, 10, 41
                item._check_connection = lambda work, sequence: None
                return item

            captured = []
            def capture_context(base, extra):
                captured.append(extra)
                return {"fixture": len(captured)}

            with patch("FamilyTelomere.prepare_context", side_effect=capture_context):
                with patch.dict(os.environ, {}, clear=False):
                    os.environ.pop("DEGAP_TEL_ALIGNER", None)
                    run_telomere(make_item("ext_mm2"))
                with patch.dict(os.environ, {"DEGAP_TEL_ALIGNER": "nucmer"}):
                    run_telomere(make_item("ext_nuc"))

            self.assertEqual(captured[0]["tel_aligner"], "minimap2")
            self.assertEqual(captured[0]["tel_preset"], "map-hifi")
            self.assertIn("minimap2", captured[0]["tools"])
            self.assertNotIn("nucmer", captured[0]["tools"])
            self.assertEqual(captured[1]["tel_aligner"], "nucmer")
            self.assertIsNone(captured[1]["tel_preset"])
            self.assertIn("nucmer", captured[1]["tools"])
            self.assertNotIn("minimap2", captured[1]["tools"])


if __name__ == "__main__":
    unittest.main()
