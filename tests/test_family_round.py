from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from ExtensionFamilies import Family, Version
from FamilyRound import SingleRound
from FamilyTools import shell_command, rg_extract_script, rg_count_script, content_hash, drop_file_cache
from GapFillerClass import mummer
from FindExtensionReads import FindExtensionReads, is_low_complexity_kmer


class CheckedToolTests(unittest.TestCase):
    def test_longest_supplement_keeps_the_entire_molecule(self):
        from FindExtensionReads import TOP_READ_COMMAND
        from DirectBridge import fasta
        seq = "ACGT" * 4500
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "rough").write_text(">other\nGATTACA\n>donor original ID\n" +
                "\n".join(seq[i:i+60] for i in range(0,len(seq),60)) + "\n>tiny\nTT\n")
            shell_command(f'TEMP_OUT="{root}/rough"; TOP1_OUT="{root}/top"\n' + TOP_READ_COMMAND, strict=True)
            self.assertEqual(list(fasta(root / "top")), [("donor", seq)])

    def test_failed_upstream_pipeline_is_not_empty_success(self):
        with self.assertRaises(subprocess.CalledProcessError):
            shell_command("false | cat >/dev/null", strict=True)
        self.assertEqual(shell_command("true | cat >/dev/null", strict=True), 0)

    @unittest.skipUnless(shutil.which("minimap2") and shutil.which("samtools"), "mapping tools required")
    def test_mapping_receipt_reuses_complete_bam_and_rejects_corruption(self):
        import os
        import shlex
        import pysam
        import FamilyTools
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "reads.fa"
            source.write_text(">read\nACGT\n")
            bam = root / "mapped.bam"
            def write_valid_bam(path, ref_name="seed"):
                with pysam.AlignmentFile(str(path), "wb", header={"HD": {"VN": "1.0"}, "SQ": [{"SN": ref_name, "LN": 4}]}):
                    pass
            def execute(command, strict):
                tokens = shlex.split(command)
                if ">" in tokens:
                    target = tokens[tokens.index(">") + 1]
                elif "-bo" in tokens:
                    target = tokens[tokens.index("-bo") + 1]
                else:
                    raise AssertionError(f"unexpected unstaged command: {command}")
                self.assertIn(".pending", target)
                write_valid_bam(target, "a")
                return 0
            cmd = f"fixture mapping command > {shlex.quote(str(bam))}"
            with patch.object(FamilyTools, "shell_command", side_effect=execute) as run:
                FamilyTools.mapped_bam(cmd, bam, [source])
                FamilyTools.mapped_bam(cmd, bam, [source])
                self.assertEqual(run.call_count, 1)
                # Finding #8a: regenerated small seed (same bytes, newer mtime) MUST hit cache
                source.write_text(">read\nACGT\n")
                os.utime(source, (source.stat().st_atime, source.stat().st_mtime + 5))
                FamilyTools.mapped_bam(cmd, bam, [source])
                self.assertEqual(run.call_count, 1)
                # Finding #8b: replaced same-size valid BAM for a different reference MUST fail
                other_bam = root / "other.bam"
                write_valid_bam(other_bam, "b")
                self.assertEqual(other_bam.stat().st_size, bam.stat().st_size)
                bam.write_bytes(other_bam.read_bytes())
                with self.assertRaisesRegex(ValueError, "mapping changed"):
                    FamilyTools.mapped_bam(cmd, bam, [source])
                self.assertEqual(run.call_count, 1)
                # Corrupt BAM bytes MUST fail
                bam.write_text("corrupt")
                with self.assertRaisesRegex(ValueError, "mapping changed"):
                    FamilyTools.mapped_bam(cmd, bam, [source])
                self.assertEqual(run.call_count, 1)

            # Finding #9a: quoted path with spaces (redirect) and -bo flag both stage atomically
            spaced_dir = root / "dir with space"; spaced_dir.mkdir()
            for label, make_cmd in (
                ("redirect_space", lambda p: f"fixture > {shlex.quote(str(p))}"),
                ("bo_space", lambda p: f"samtools view -bo {shlex.quote(str(p))} in.sam"),
            ):
                with self.subTest(label=label):
                    out_bam = spaced_dir / f"{label}.bam"
                    with patch.object(FamilyTools, "shell_command", side_effect=execute):
                        FamilyTools.mapped_bam(make_cmd(out_bam), out_bam, [source])
                    self.assertTrue(out_bam.is_file())
                    self.assertFalse(list(spaced_dir.glob("*.pending")))

            # Finding #9b: failing command preserves existing BAM without receipt
            existing = root / "existing.bam"
            write_valid_bam(existing, "keep")
            original_bytes = existing.read_bytes()
            def failing_exec(command, strict):
                tokens = shlex.split(command)
                target = tokens[tokens.index("-bo") + 1]
                Path(target).write_bytes(b"FAIL")
                raise subprocess.CalledProcessError(1, command)
            with patch.object(FamilyTools, "shell_command", side_effect=failing_exec):
                with self.assertRaises(subprocess.CalledProcessError):
                    FamilyTools.mapped_bam(f"samtools view -bo {shlex.quote(str(existing))} in.sam", existing, [source])
            self.assertEqual(existing.read_bytes(), original_bytes)
            self.assertFalse(list(root.glob("*.pending")))

            # Round-4 positive regressions: relative output BAM in job cwd AND prefix-sharing input path
            sam_in = root / "in.sam"
            sam_in.write_text("@HD\tVN:1.0\n@SQ\tSN:a\tLN:4\n")
            job_dir = root / "rel_job"; job_dir.mkdir()
            prev_cwd = os.getcwd()
            try:
                os.chdir(job_dir)
                FamilyTools.mapped_bam(f"samtools view -bo out.bam {shlex.quote(str(sam_in))}", Path("out.bam"), [sam_in])
                self.assertTrue((job_dir / "out.bam").is_file())
                self.assertFalse(list(job_dir.glob("*.pending")))
            finally:
                os.chdir(prev_cwd)

            prefix_bam = root / "sorted.bam"
            prefix_in = root / "sorted.bam.unsorted"
            prefix_in.write_text("@HD\tVN:1.0\n@SQ\tSN:a\tLN:4\n")
            FamilyTools.mapped_bam(
                f"samtools view -bo {shlex.quote(str(prefix_bam))} {shlex.quote(str(prefix_in))}",
                prefix_bam,
                [prefix_in],
            )
            self.assertTrue(prefix_bam.is_file())
            self.assertFalse(list(root.glob("*.pending")))

            # Finding #9c: opaque unstaged command, compound chains, and multi-target commands are rejected BEFORE execution
            with patch.object(FamilyTools, "shell_command", side_effect=AssertionError("must not run unsafe cmd")):
                with self.assertRaisesRegex(ValueError, "atomic staging|atomically staged"):
                    FamilyTools.mapped_bam("opaque_tool_without_output_flag", root / "opaque.bam", [source])
                q_ex = shlex.quote(str(existing))
                for unsafe_cmd in (
                    f"samtools view -bo {q_ex} in.sam && truncate -s 4 {q_ex} && false",
                    f"samtools view -bo {q_ex} in.sam; truncate -s 4 {q_ex}",
                    f"samtools view -bo {q_ex} in.sam || true",
                    f"samtools view -bo {q_ex} $(echo in.sam)",
                    f"samtools view -bo {q_ex} in.sam | tee {q_ex}",
                ):
                    with self.subTest(unsafe_cmd=unsafe_cmd), self.assertRaises(ValueError):
                        FamilyTools.mapped_bam(unsafe_cmd, existing, [source])
            self.assertEqual(existing.read_bytes(), original_bytes)

    def test_required_mummer_input_failure_propagates(self):
        with self.assertRaises(FileNotFoundError):
            mummer("/nonexistent-degap-family-input", "also-missing", "unused", strict=True)

    @unittest.skipUnless(shutil.which("rg"), "rg required")
    def test_rg_no_match_is_normal_but_missing_input_is_error(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "kmers").write_text("CCCC\n")
            (root / "reads").write_text(">read\nAAAA\n")
            script = (f'set -e\nKMER_FILE="{root}/kmers"\nPART_FILE="{root}/reads"\n'
                      f'TEMP_OUT="{root}/output"\n' + rg_extract_script("$TEMP_OUT"))
            shell_command(script, strict=True)
            self.assertEqual((root / "output").read_text(), "")
            with self.assertRaises(subprocess.CalledProcessError):
                shell_command(script.replace(f'{root}/reads', f'{root}/missing'), strict=True)

    @unittest.skipUnless(shutil.which("rg"), "rg required")
    def test_rg_extract_single_pass_top1_and_count_script(self):
        from DirectBridge import fasta
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "kmers").write_text("GATTACA\n")
            (root / "reads").write_text(
                ">short\nAAGATTACAAA\n"
                ">skip\nCCCCCCCCCCC\n"
                ">longest desc\nTTTTGATTACATTTTGGGGCCCC\n"
                ">tie\nAAAAGATTACAAAAA\n"
            )
            script = (
                f'set -e\nKMER_FILE="{root}/kmers"\nPART_FILE="{root}/reads"\n'
                f'RG_OUT="{root}/rough.fa"\nTOP1_OUT="{root}/top1.fa"\n'
                + rg_extract_script("$RG_OUT", top1_destination="$TOP1_OUT", strict=True)
            )
            shell_command(script, strict=True)
            self.assertEqual(
                [name for name, _ in fasta(root / "rough.fa")],
                ["short", "longest", "tie"],
            )
            self.assertEqual(
                list(fasta(root / "top1.fa")),
                [("longest", "TTTTGATTACATTTTGGGGCCCC")],
            )
            # No-match clears stale top1 and yields empty rough output
            (root / "kmers").write_text("ZZZZZZZ\n")
            shell_command(script, strict=True)
            self.assertEqual((root / "rough.fa").read_text(), "")
            self.assertFalse((root / "top1.fa").exists())

            # Streaming k-mer counter (no .raw file, no sort)
            (root / "queries").write_text("GATTACA\nCCCC\nZZZZ\n")
            count_script = (
                f'set -e\nQUERY_FILE="{root}/queries"\nPART_FILE="{root}/reads"\n'
                f'COUNT_FILE="{root}/counts.txt"\n'
                + rg_count_script("$COUNT_FILE", strict=True)
            )
            shell_command(count_script, strict=True)
            counts = dict(
                (line.split()[0], int(line.split()[1]))
                for line in (root / "counts.txt").read_text().splitlines()
                if line.strip()
            )
            self.assertEqual(counts, {"GATTACA": 3, "CCCC": 3})
            with self.assertRaises(subprocess.CalledProcessError):
                shell_command(count_script.replace(f'{root}/reads', f'{root}/missing'), strict=True)

    def test_extract_kmers_simple_skips_microsatellite_tail_with_fallback(self):
        self.assertTrue(is_low_complexity_kmer("AT" * 20 + "A"))
        self.assertTrue(is_low_complexity_kmer("AC" * 20 + "A"))
        self.assertTrue(is_low_complexity_kmer("TGTCT" * 8 + "T"))
        self.assertTrue(is_low_complexity_kmer("A" * 41))
        self.assertTrue(is_low_complexity_kmer("ACGTACGTNNACGTACGTACGTACGTACGTACGTACGTACG"))
        self.assertFalse(is_low_complexity_kmer("ACGTACGT"))  # short synthetic k-mer
        rng = random.Random(42)
        normal_dna = "".join(rng.choice("ACGT") for _ in range(12000))
        self.assertFalse(is_low_complexity_kmer(normal_dna[:41]))

        with tempfile.TemporaryDirectory() as directory:
            finder = object.__new__(FindExtensionReads)
            finder.roundInput = SimpleNamespace(
                elongation=SimpleNamespace(
                    roundDir=directory,
                    base=SimpleNamespace(flag="left"),
                )
            )
            # 12 kb normal DNA followed by 10 kb (AT)_n microsatellite tail near gap end
            seed_with_tail = normal_dna + ("AT" * 5000)
            kmers = finder.extract_kmers_simple(seed_with_tail, kmer_size=41, kmer_num=20, interval=369)
            self.assertEqual(len(kmers), 20)
            self.assertTrue(all(not is_low_complexity_kmer(k) for k in kmers))

            # Pure microsatellite seed falls back cleanly instead of returning empty
            pure_repeat = "AT" * 2000
            fallback = finder.extract_kmers_simple(pure_repeat, kmer_size=41, kmer_num=10, interval=369)
            self.assertGreater(len(fallback), 0)

    def test_drop_file_cache_and_content_hash_handle_regular_files(self):
        import hashlib
        with tempfile.TemporaryDirectory() as directory:
            sample = Path(directory) / "sample.fa"
            payload = b">r1\n" + (b"ACGT" * 256) + b"\n"
            sample.write_bytes(payload)
            drop_file_cache(sample, min_bytes=0)
            self.assertEqual(content_hash(sample), hashlib.sha256(payload).hexdigest())

    def test_single_process_minimap2_bounds_minimizers_and_suppresses_secondary(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            seed = root / "hifi.inputCutSequence.fasta"
            reads = root / "hifi.kmer.Reads.left.fa"
            seed.write_text(">seed\n" + ("ACGT" * 200) + "\n")
            reads.write_text(">r1\n" + ("ACGT" * 200) + "\n")
            finder = object.__new__(FindExtensionReads)
            finder.strict_tools = True
            finder.roundInput = SimpleNamespace(
                hifiInputSeq=str(seed),
                ontInputSeq=str(seed),
                inputSeq=str(seed),
                elongation=SimpleNamespace(
                    roundDir=str(root),
                    base=SimpleNamespace(data_type="mixed", thread=4),
                ),
            )
            captured = []
            with patch("FindExtensionReads.mapped_bam", side_effect=lambda cmd, bam, inputs: (captured.append(cmd), 0)[1]):
                _, cmd, _ = finder._single_process_minimap2(str(reads), str(root / "out.bam"), str(root / "ext.fa"))
            self.assertEqual(len(captured), 1)
            self.assertIn("-U 40,50", cmd)
            self.assertIn("--secondary=no", cmd)
            self.assertIn("-ax map-hifi", cmd)


class SingleRoundTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.seed = self.root / "seed.fa"
        self.seed.write_text(">seed\n" + "ACGT" * 10 + "\n")
        self.shared_index = {"read1": "fixture"}
        self.base = SimpleNamespace(out=str(self.root), data_type="hifi", seedLen=20,
                                    hifiSeedLen=20, ontSeedLen=20, thread=1, kmer_size=5,
                                    kmer_num=4, kmer_filter=False, readsDict=self.shared_index,
                                    flag="unchanged", edge=500, reads="fixture.fa")
        self.runner = SingleRound(self.base, context={"fixture": 1})
        self.family = Family("L", "rightward", [Version.capture("L", 0, self.seed)], attempts=1)
        self.calls = []
        self.attempt = self.root / "attempt"
        self.attempt.mkdir()

    def reads(self, seed, last_reads, used_reads, kmer_size, kmer_num, out):
        self.calls.append("reads")
        self.assertIs(seed.elongation.base.readsDict, self.shared_index)
        self.assertIsNone(seed.elongation.base.terminalSeq)
        self.assertTrue(seed.elongation.base.family_mode)
        path = Path(seed.elongation.roundDir) / "reads.fa"
        path.write_text(">read1\n" + "ACGT" * 10 + "AAAAA\n")
        return SimpleNamespace(note="", extensionReads=str(path), extensionReadsNum=1,
                               roundInput=seed)

    def contigs(self, reads, data_type, ont_reads, original_reads_info):
        self.calls.append("assembly")
        seed = reads.roundInput
        from Bio import SeqIO
        sequence = str(SeqIO.read(seed.inputSeq, "fasta").seq)
        sequence = sequence + "AAAAA" if seed.elongation.base.flag == "left" else "AAAAA" + sequence
        path = Path(seed.elongation.roundDir) / "extension.fa"
        path.write_text(">ctg\n" + sequence + "\n")
        return SimpleNamespace(extensionReads=reads, selectContigNote="", extensionLength=5,
                               extensionSequence=str(path), extensionContigID=["ctg"],
                               hifiasmResultDict={"ctg": ["read1"]})

    def run_adapter(self, family=None):
        with patch("FindExtensionReads.FindExtensionReads", side_effect=self.reads), \
             patch("FindExtensionContigs.FindExtensionContigs", side_effect=self.contigs):
            return self.runner(family or self.family, self.attempt)

    def test_left_round_uses_existing_seed_and_splice_without_fixed_terminal(self):
        with patch("GapFillerClass.OutputSequence.linkgap", side_effect=AssertionError("fixed target used")):
            result = self.run_adapter()
        self.assertEqual(result.used_reads, ("read1",))
        self.assertEqual(Path(result.sequence_path).read_text().splitlines()[1], "ACGT" * 10 + "AAAAA")
        self.assertEqual(self.base.flag, "unchanged")
        self.assertFalse(hasattr(self.base, "family_mode"))

    def test_right_round_uses_left_end_and_prepends(self):
        family = Family("R", "leftward", [Version.capture("R", 0, self.seed)], attempts=1)
        result = self.run_adapter(family)
        self.assertEqual(Path(result.sequence_path).read_text().splitlines()[1], "AAAAA" + "ACGT" * 10)

    def test_mixed_different_seed_lengths_merge_against_actual_contig_seed(self):
        self.base.data_type = "mixed"
        self.base.hifiSeedLen = 20
        self.base.ontSeedLen = 30
        result = self.run_adapter()
        self.assertEqual(Path(result.sequence_path).read_text().splitlines()[1], "ACGT" * 10 + "AAAAA")

    def test_short_initial_sequence_merges_without_duplication(self):
        self.base.hifiSeedLen = self.base.seedLen = 100
        result = self.run_adapter()
        self.assertEqual(Path(result.sequence_path).read_text().splitlines()[1], "ACGT" * 10 + "AAAAA")

    def test_identical_extension_is_shared_across_endpoint_searches(self):
        self.runner = SingleRound(self.base, context={"fixture": 1}, shared_cache=self.root / "shared")
        first = self.run_adapter()
        copied_seed = self.root / "copied.fa"
        copied_seed.write_bytes(self.seed.read_bytes())
        other = Family("other-candidate", "rightward", [Version.capture("other-candidate", 0, copied_seed)], attempts=1)
        self.attempt = self.root / "second-search-attempt"
        self.attempt.mkdir()
        second = self.run_adapter(other)
        self.assertEqual(first, second)
        self.assertEqual(self.calls, ["reads", "assembly"])
        self.assertTrue((self.attempt / "shared-stage.json").exists())

    def test_completed_reads_and_assembly_stages_reused(self):
        result = self.run_adapter()
        again = self.run_adapter()
        self.assertEqual(result, again)
        self.assertEqual(self.calls, ["reads", "assembly"])

    def test_assembly_failure_preserves_completed_reads_and_archives_partial_assembly(self):
        def fail(*args):
            (self.attempt / "assembly" / "partial.gfa").write_text("partial")
            raise RuntimeError("assembly tool failure")
        with patch("FindExtensionReads.FindExtensionReads", side_effect=self.reads), \
             patch("FindExtensionContigs.FindExtensionContigs", side_effect=fail):
            with self.assertRaisesRegex(RuntimeError, "tool failure"):
                self.runner(self.family, self.attempt)
        result = self.run_adapter()
        self.assertIsNotNone(result.sequence_path)
        self.assertEqual(self.calls, ["reads", "assembly"])
        partial, = self.attempt.glob("assembly.incomplete.*/partial.gfa")
        self.assertEqual(partial.read_text(), "partial")

    def test_successful_assembler_survives_later_contig_selection_failure(self):
        calls = self.calls
        fail_once = [True]
        class StagedContigs:
            def __init__(self, reads, *args):
                self.extensionReads = reads
                reads.roundInput.elongation.base.family_assembler(self)
                if fail_once[0]:
                    fail_once[0] = False
                    raise RuntimeError("selection interrupted after assembly")
                self.selectContigNote = ""
                self.extensionLength = 5
                self.extensionContigID = ["ctg"]
                self.hifiasmResultDict = {"ctg": ["read1"]}
                path = Path(reads.roundInput.elongation.roundDir) / "extension.fa"
                path.write_text(">ctg\n" + str(reads.roundInput.inputSeedSequence.seq) + "AAAAA\n")
                self.extensionSequence = str(path)
            def hifiasm(self):
                calls.append("hifiasm")
                path = Path(self.extensionReads.roundInput.elongation.roundDir) / "assembled.fa"
                path.write_text(">ctg\nAAAAA\n")
                self.hifiasmResult = str(path)
        with patch("FindExtensionReads.FindExtensionReads", side_effect=self.reads), \
             patch("FindExtensionContigs.FindExtensionContigs", StagedContigs):
            with self.assertRaisesRegex(RuntimeError, "selection interrupted"):
                self.runner(self.family, self.attempt)
            result = self.runner(self.family, self.attempt)
        self.assertEqual(calls, ["reads", "hifiasm"])
        self.assertIsNotNone(result.sequence_path)

    def test_corrupt_completed_reads_are_not_recomputed(self):
        self.run_adapter()
        (self.attempt / "reads" / "reads.fa").write_text("corrupt")
        with self.assertRaisesRegex(ValueError, "artifact changed"):
            self.run_adapter()
        self.assertEqual(self.calls, ["reads", "assembly"])

    def test_read_tool_error_note_is_not_family_exhaustion(self):
        with patch("FindExtensionReads.FindExtensionReads", return_value=SimpleNamespace(note="initializationError")):
            with self.assertRaisesRegex(RuntimeError, "not a normal"):
                self.runner(self.family, self.attempt)

    def test_normal_read_stop_skips_assembly(self):
        with patch("FindExtensionReads.FindExtensionReads", return_value=SimpleNamespace(note="kmerFilterNoReads")), \
             patch("FindExtensionContigs.FindExtensionContigs", side_effect=AssertionError("should not assemble")):
            result = self.runner(self.family, self.attempt)
        self.assertEqual(result.stop_reason, "kmerFilterNoReads")
        self.assertIsNone(result.sequence_path)

    def test_empty_contig_selection_is_a_normal_family_stop(self):
        from FindExtensionContigs import FindExtensionContigs
        def empty_assembly(obj):
            path = Path(obj.extensionReads.roundInput.elongation.roundDir) / "empty.fa"
            path.write_text("")
            obj.hifiasmResult = str(path)
            obj.hifiasmResultDict = {}
        def empty_read_common(obj):
            obj.readCommonResult = obj.hifiasmResult
            obj.extensionSeqNote = "no accurate assembly or read"
        with patch("FindExtensionReads.FindExtensionReads", side_effect=self.reads), \
             patch.object(FindExtensionContigs, "hifiasm", empty_assembly), \
             patch.object(FindExtensionContigs, "readCommon", empty_read_common):
            result = self.runner(self.family, self.attempt)
        self.assertEqual(result.stop_reason, "no_extension_contigs")
        self.assertIsNone(result.sequence_path)

    def test_loop_prevention_is_local_to_family(self):
        self.family.used_reads = ["read1"]
        self.family.last_reads = []
        self.assertEqual(self.run_adapter().stop_reason, "no_new_extension_reads")

    def test_hifiasm_failure_does_not_fall_back_to_apparent_exhaustion(self):
        from FindExtensionContigs import FindExtensionContigs
        two_reads = self.attempt / "two_reads.fa"
        two_reads.write_text(">r1\nACGT\n>r2\nTGCA\n")
        obj = FindExtensionContigs.__new__(FindExtensionContigs)
        obj.strict_tools = True
        obj.data_type = "hifi"
        obj.extensionReads = SimpleNamespace(roundInput=SimpleNamespace(
            elongation=SimpleNamespace(roundDir=str(self.attempt), base=self.base)))
        obj.prepareHifiasmReads = lambda: str(two_reads)
        def command(cmd, **kwargs):
            if cmd.startswith("hifiasm -i"):
                return subprocess.CompletedProcess(cmd, 1, "partial", "assembler failure")
            return subprocess.CompletedProcess(cmd, 0, "/fixture/hifiasm", "")
        with patch("FindExtensionContigs.shutil.which", return_value="/fixture/hifiasm"), \
             patch("FindExtensionContigs.subprocess.run", side_effect=command):
            with self.assertRaises(subprocess.CalledProcessError):
                obj.hifiasm()

    def test_zero_exit_hifiasm_error_is_not_normal_exhaustion(self):
        from FindExtensionContigs import FindExtensionContigs, HifiasmExecutionError
        two_reads = self.attempt / "two_reads_err.fa"
        two_reads.write_text(">r1\nACGT\n>r2\nTGCA\n")
        for strict in (True, False):
            for channel in ("stdout", "stderr"):
                with self.subTest(strict=strict, channel=channel):
                    obj = FindExtensionContigs.__new__(FindExtensionContigs)
                    obj.strict_tools, obj.data_type = strict, "hifi"
                    obj.extensionReads = SimpleNamespace(roundInput=SimpleNamespace(
                        elongation=SimpleNamespace(roundDir=str(self.attempt), base=self.base)))
                    obj.prepareHifiasmReads = lambda: str(two_reads)
                    def command(cmd, **kwargs):
                        if cmd.startswith("hifiasm -i"):
                            error = "[ERROR] input is in fasta format rather than fastq format"
                            return subprocess.CompletedProcess(cmd, 0, error if channel=="stdout" else "",
                                                               error if channel=="stderr" else "")
                        return subprocess.CompletedProcess(cmd, 0, "/fixture/hifiasm", "")
                    with patch("FindExtensionContigs.shutil.which", return_value="/fixture/hifiasm"), \
                         patch("FindExtensionContigs.subprocess.run", side_effect=command):
                        with self.assertRaisesRegex(HifiasmExecutionError, "exit 0"):
                            obj.hifiasm()
                    self.assertFalse(Path(obj.hifiasmResult).exists())

    def test_zero_exit_without_assembly_artifact_is_tool_failure(self):
        from FindExtensionContigs import FindExtensionContigs, HifiasmExecutionError
        two_reads = self.attempt / "two_reads_nogfa.fa"
        two_reads.write_text(">r1\nACGT\n>r2\nTGCA\n")
        obj = FindExtensionContigs.__new__(FindExtensionContigs)
        obj.strict_tools, obj.data_type = True, "hifi"
        obj.extensionReads = SimpleNamespace(roundInput=SimpleNamespace(
            elongation=SimpleNamespace(roundDir=str(self.attempt), base=self.base)))
        obj.prepareHifiasmReads = lambda: str(two_reads)
        with patch("FindExtensionContigs.shutil.which", return_value="/fixture/hifiasm"), \
             patch("FindExtensionContigs.subprocess.run", return_value=subprocess.CompletedProcess("tool",0,"ok","")):
            with self.assertRaisesRegex(HifiasmExecutionError,"no primary-contig GFA"):
                obj.hifiasm()
        self.assertFalse(Path(obj.hifiasmResult).exists())

    def test_single_input_read_skips_hifiasm_without_invoking_assembler(self):
        from FindExtensionContigs import FindExtensionContigs, _count_input_reads
        one_fq = self.attempt / "one_ont.fastq"
        one_fq.write_text("@read1\nACGTACGT\n+\n@IIIIIII\n")
        two_fq = self.attempt / "two_ont.fastq"
        two_fq.write_text("@read1\nACGTACGT\n+\n@IIIIIII\n@read2\nTGCATGCA\n+\nIIIIIIII\n")
        self.assertEqual(_count_input_reads([str(one_fq)]), 1)
        self.assertEqual(_count_input_reads([str(two_fq)]), 2)
        for mode, path in (("ont", one_fq), ("hifi", self.seed)):
            with self.subTest(mode=mode):
                obj = FindExtensionContigs.__new__(FindExtensionContigs)
                obj.strict_tools = True
                obj.data_type = mode
                obj.extensionReads = SimpleNamespace(roundInput=SimpleNamespace(
                    elongation=SimpleNamespace(roundDir=str(self.attempt / f"one_{mode}"), base=self.base)))
                obj.prepareHifiasmReads = lambda p=path: str(p)
                with patch("FindExtensionContigs.shutil.which", return_value="/fixture/hifiasm"), \
                     patch("FindExtensionContigs.subprocess.run", side_effect=AssertionError("hifiasm must not run on 1 read")):
                    obj.hifiasm()
                self.assertEqual(obj.hifiasmResultDict, {})
                self.assertFalse(Path(obj.hifiasmResult).exists())
                self.assertIn("single input read", obj.hifiasmCommand)

    def test_semantic_assembler_failure_does_not_publish_stage_receipt(self):
        from FindExtensionContigs import FindExtensionContigs, HifiasmExecutionError
        with patch("FindExtensionReads.FindExtensionReads",side_effect=self.reads), \
             patch.object(FindExtensionContigs,"hifiasm",side_effect=HifiasmExecutionError("[ERROR] invalid input")):
            with self.assertRaises(HifiasmExecutionError):
                self.runner(self.family,self.attempt)
        self.assertTrue((self.attempt / "reads/stage.json").exists())
        self.assertFalse((self.attempt / "assembler/stage.json").exists())
        self.assertFalse((self.attempt / "assembly/stage.json").exists())

    def test_missing_hifiasm_is_not_a_normal_stop(self):
        from FindExtensionContigs import FindExtensionContigs
        obj = FindExtensionContigs.__new__(FindExtensionContigs)
        obj.strict_tools = True
        obj.data_type = "hifi"
        obj.extensionReads = SimpleNamespace(roundInput=SimpleNamespace(
            elongation=SimpleNamespace(roundDir=str(self.attempt), base=self.base)))
        obj.prepareHifiasmReads = lambda: str(self.seed)
        with patch("FindExtensionContigs.subprocess.run", return_value=subprocess.CompletedProcess("which", 1, "", "")):
            with self.assertRaisesRegex(FileNotFoundError, "hifiasm"):
                obj.hifiasm()

    def test_reads_constructor_propagates_mapping_error_in_family_mode(self):
        elongation = self.runner._elongation(self.family, self.attempt)
        seed = SimpleNamespace(elongation=elongation)
        with patch.object(FindExtensionReads, "minimap2", side_effect=RuntimeError("mapping failure")):
            with self.assertRaisesRegex(RuntimeError, "mapping failure"):
                FindExtensionReads(seed, [], [], 5, 4, out=self.base.out)

    def test_reads_constructor_handles_kmer_no_reads_without_attribute_error(self):
        elongation = self.runner._elongation(self.family, self.attempt)
        seed = SimpleNamespace(elongation=elongation)
        with patch.object(FindExtensionReads, "minimap2", return_value=None):
            reads = FindExtensionReads(seed, [], [], 5, 4, out=self.base.out)
        self.assertEqual(reads.note, "kmerFilterNoReads")
        self.assertEqual(reads.extensionReadsNum, 0)
        self.assertEqual(reads.selectMappingQuality, 20)
        self.assertEqual(reads.selectAlignmentLength, 3000)
        self.assertEqual(reads.readsExtensionLength, 1000)
        self.assertEqual(reads.extensionReadsEdge, 10)
        # Log written by early exit must remain parseable by readlog().
        reloaded = FindExtensionReads.__new__(FindExtensionReads)
        reloaded.log = reads.log
        reloaded.readlog()
        self.assertEqual(reloaded.note, "kmerFilterNoReads")
        self.assertEqual(reloaded.selectMappingQuality, 20)
        self.assertEqual(reloaded.extensionReadsNum, 0)

    def test_reads_constructor_runs_mixed_ont_fallback_after_hifi_kmer_no_reads(self):
        self.base.data_type = "mixed"
        self.base.ont_reads = str(self.seed)
        elongation = self.runner._elongation(self.family, self.attempt)
        seed = SimpleNamespace(elongation=elongation)
        ont_called = []

        def fake_ont(inst):
            ont_called.append(True)
            inst.ont_extensionReadsNum = 2

        with patch.object(FindExtensionReads, "minimap2", return_value=None), \
             patch.object(FindExtensionReads, "processONTExtensionReads", autospec=True, side_effect=fake_ont):
            reads = FindExtensionReads(seed, [], [], 5, 4, out=self.base.out)
        self.assertEqual(ont_called, [True])
        self.assertEqual(reads.note, "kmerFilterNoReads")
        self.assertEqual(reads.extensionReadsNum, 0)
        self.assertEqual(reads.ont_extensionReadsNum, 2)
        self.assertEqual(reads.mixed_mode_status, "ont_only")
        self.assertNotIn("_ont_seed_cache", vars(reads))

    def test_single_round_serializes_mixed_ont_fallback_with_seqrecord_seed_cache(self):
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        from FamilyRound import _state

        self.base.data_type = "mixed"
        self.base.ont_reads = str(self.seed)
        elongation = self.runner._elongation(self.family, self.attempt)
        seed = SimpleNamespace(elongation=elongation)

        def fake_ont(inst):
            inst._ont_seed_cache = (("ont.fa", 123, 456), SeqRecord(Seq("ACGTACGT"), id="seed"))
            inst.ont_extensionReadsNum = 3

        with patch.object(FindExtensionReads, "minimap2", return_value=None), \
             patch.object(FindExtensionReads, "processONTExtensionReads", autospec=True, side_effect=fake_ont):
            reads = FindExtensionReads(seed, [], [], 5, 4, out=self.base.out)
        self.assertNotIn("_ont_seed_cache", vars(reads))
        state = _state(reads, ("roundInput",))
        self.assertEqual(state["mixed_mode_status"], "ont_only")
        self.assertEqual(state["ont_extensionReadsNum"], 3)

        # Even if a caller populates a transient *_cache holding a SeqRecord,
        # _state() must exclude it rather than raising TypeError.
        reads._ont_seed_cache = (("ont.fa", 123, 456), SeqRecord(Seq("ACGTACGT"), id="seed"))
        state2 = _state(reads, ("roundInput",))
        self.assertNotIn("_ont_seed_cache", state2)
        self.assertEqual(state2["mixed_mode_status"], "ont_only")

    def test_reads_constructor_handles_input_file_not_found_without_attribute_error(self):
        elongation = self.runner._elongation(self.family, self.attempt)
        seed = SimpleNamespace(elongation=elongation)

        def fake_min_ext(inst):
            inst.note = "inputFileNotFound"

        with patch.object(FindExtensionReads, "minimap2", return_value=("aln.bam", "cmd", "0")), \
             patch.object(FindExtensionReads, "minimumExtensionReads", autospec=True, side_effect=fake_min_ext):
            reads = FindExtensionReads(seed, [], [], 5, 4, out=self.base.out)
        self.assertEqual(reads.note, "inputFileNotFound")
        self.assertEqual(reads.extensionReadsNum, 0)
        self.assertEqual(reads.selectMappingQuality, 20)


@unittest.skipUnless(all(shutil.which(tool) for tool in ("minimap2", "samtools", "hifiasm", "nucmer", "delta-filter", "show-coords")),
                     "Full extension toolchain required")
class RealSingleRoundTests(unittest.TestCase):
    def test_actual_reads_mapping_assembly_and_historical_closure(self):
        from Bio import SeqIO
        from ExtensionFamilies import FamilySearch
        from FamilyOverlap import MummerOverlap, joined_sequence
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            rng = random.Random(3913)
            truth = "".join(rng.choices("ACGT", k=60000))
            left, right, reads = root / "left.fa", root / "right.fa", root / "reads.fa"
            left.write_text(">left\n" + truth[:20000] + "\n")
            right.write_text(">right\n" + truth[40000:] + "\n")
            reads.write_text("".join(f">read{i}\n{truth[start:start+20000]}\n"
                                     for i, start in enumerate(range(0, 40001, 1000))))
            index = SeqIO.index(str(reads), "fasta")
            try:
                from GapFiller import GapFiller
                from FamilyResult import load_result
                params = ["gapfiller", 2, 2, str(reads), str(root / "search"), str(left), str(right),
                          "left", 500, None, None, None, 6, "hifi", None,
                          index, 20000, 15000, None, None, None]
                gap = GapFiller(params, [41, 4, False])
                search = gap.Elongation.search
                self.assertEqual(load_result(root / "search")["status"], "closed")
                self.assertEqual(search.status, "closed")
                winner = search.winner
                a = search.families[winner.left_family].versions[winner.left_version]
                b = search.families[winner.right_family].versions[winner.right_version]
                self.assertEqual(joined_sequence(winner, a, b), truth)
                self.assertGreater(search.total_rounds, 0)
                self.assertGreaterEqual(search.families["L"].current.number, 1)
                self.assertGreaterEqual(search.families["R"].current.number, 1)
            finally:
                index.close()


if __name__ == "__main__":
    unittest.main()


class TandemRetryTests(unittest.TestCase):
    def test_v1_budgeted_retry_resume_cache_isolation_and_core(self):
        from ExtensionFamilies import AttemptResult, FamilySearch, read_json
        from FamilyOverlap import read_sequence
        from TandemTail import backoff_plan

        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            rng = random.Random(83)
            core = "".join(rng.choices("ACGT", k=8000)) + "C"
            tail = "TA" * 1600
            seed = root / "s.fa"
            seed.write_text(">seed\n" + core + "\n")
            base = SimpleNamespace(allow_terminal_backoff="tandem_only")
            runner = SingleRound(base, context={}, shared_cache=root / "stages")
            seen = []

            def execute(family, path, identity):
                seen.append(identity)
                actual = read_sequence(runner._elongation(family, path).roundInputSeq)
                if family.current.number == 0:
                    seq = actual + tail
                elif not family.anchor_backoff:
                    return AttemptResult(stop_reason="no_extension_contigs")
                else:
                    if len(seen) == 3:
                        raise InterruptedError("fixture")
                    self.assertEqual(actual, core[:-100])
                    seq = core + tail + "GATTACA"
                path.mkdir(exist_ok=True)
                out = path / "out.fa"
                out.write_text(">v\n" + seq + "\n")
                return AttemptResult(str(out), ("A",))

            def build():
                return FamilySearch(
                    root / "search", [("L", "rightward", seed)], primary="L", context={}, max_rounds=3
                )

            with patch.object(runner, "_execute", side_effect=execute):
                with self.assertRaises(InterruptedError):
                    build().run(runner, lambda *_: [])
                search = build()
                self.assertEqual(search.families["L"].anchor_backoff, 3300)
                search.run(runner, lambda *_: [])
            self.assertEqual(search.total_rounds, 3)
            self.assertEqual(seen[-1], seen[-2])
            self.assertEqual(search.families["L"].added_bases, 3207)
            family = search.families["L"]
            family.versions.pop()
            family.anchor_backoff = 0
            family.retry_plan = None
            with patch.object(runner, "_execute", return_value=AttemptResult(stop_reason="no_growth")):
                runner._call(family, root / "zero")
                k = read_json(root / "zero/shared-stage.json")["identity"]
                self.assertEqual(
                    read_sequence(runner._elongation(family, root / "zero").roundInputSeq), core + tail
                )
                family.retry_plan = backoff_plan(core + tail, "R", False)
                family.anchor_backoff = 3300
                runner._call(family, root / "retry")
                self.assertNotEqual(k, read_json(root / "retry/shared-stage.json")["identity"])
            wrong = root / "changed.fa"
            wrong.write_text(">wrong\n" + "T" + core + tail + "TT\n")
            with patch.object(runner,'_call',return_value=AttemptResult(str(wrong),('read',))):self.assertEqual(runner(family,root).stop_reason,'anchor_backoff_changed_core')
