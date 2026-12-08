import argparse
from pathlib import Path
import os
import subprocess
import sys
import tempfile
from types import SimpleNamespace as NS
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from GapFillDefaults import add_options, format_options, use_kmers
from FindExtensionReads import FindExtensionReads


class AdaptiveTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.full = self.root / "parent.fa"
        self.full.write_text(">parent\nACGT\n")
        self.candidate = self.root / "candidates.fa"
        self.finder = object.__new__(FindExtensionReads)
        f = self.finder
        f.strict_tools = True
        f.kmer_num = 3
        f.kmer_size = 5
        f.roundInput = NS(
            inputSeq="seed",
            hifiInputSeq="hifi.seed",
            ontInputSeq="ont.seed",
            elongation=NS(
                roundDir=str(self.root),
                base=NS(
                    data_type="mixed",
                    tag="left",
                    flag="left",
                    ont_reads=str(self.full),
                    thread=1,
                    kmer_filter=True,
                ),
            ),
        )
        f.ont_extensionReads = str(self.root / "ont.extension.fa")

    def test_both_primary_platforms_and_mixed_second_leg(self):
        f = self.finder
        for platform in ("hifi", "ont", "mixed"):
            for count in (0, 1, 2, 3):
                f.roundInput.elongation.base.data_type = platform
                self.candidate.write_text("".join(f">c{i}\nT\n" for i in range(count)))
                candidate = str(self.candidate) if count else None
                with (
                    patch.object(f, "_get_reads_path", return_value=str(self.full)),
                    patch.object(f, "_single_process_minimap2", return_value="mapped") as mapper,
                    patch.object(f, "kmerfilter", return_value=candidate),
                    patch.object(f, "samFilter", return_value=[]),
                ):
                    if platform == "mixed":
                        f._ont_screen_result = candidate
                        f.processONTExtensionReads()
                        self.assertEqual(mapper.call_args.kwargs["platform"], "ont")
                    else:
                        self.assertEqual(f.minimap2(), "mapped")
                    self.assertEqual(
                        mapper.call_args.args[0], str(self.full if count < 3 else self.candidate)
                    )
        for log in ("kmer_filtering.log", "round.log"):
            text = (self.root / log).read_text()
            self.assertIn("kmer_fallback_reason=kmerFilterNoReads", text)
            self.assertIn("kmer_fallback_reason=fewer_than_3_candidates platform=ont", text)

    def test_opt_out_and_errors(self):
        f = self.finder
        with patch.dict(os.environ, DEGAP_NO_KMER_FALLBACK="1"):
            self.assertIsNone(f._candidate_pool(None, "hifi"))
            self.assertFalse((self.root / "round.log").exists())
        with self.assertRaises(FileNotFoundError):
            f._candidate_pool(self.candidate, "ont")
        with patch.object(f, "kmerfilter", side_effect=subprocess.CalledProcessError(2, "rg")):
            with self.assertRaises(subprocess.CalledProcessError):
                f.minimap2()

    def test_inclusive_per_platform_threshold_and_cli(self):
        p = argparse.ArgumentParser()
        add_options(p, p, gapfill=True)
        gb = self.full.stat().st_size / 2**30
        for argv, want in [
            ([], True),
            (["--no-kmer-filter"], False),
            (["--kmer_filter"], True),
            (["--kmer-mode", "off"], False),
            (["--kmer-mode", "on"], True),
            (["--kmer-mode", "auto", "--kmer-auto-max-gb", str(gb)], False),
            (["--kmer-mode", "auto", "--kmer-auto-max-gb", "0"], True),
        ]:
            options = vars(p.parse_args(argv))
            self.assertEqual(use_kmers(options, self.full), want)
            self.assertEqual(
                options, vars(p.parse_args([v for pair in format_options(options) for v in pair]))
            )

    def test_missing_bound_working_pool_raises_instead_of_parent_fallback(self):
        f = self.finder
        processed = self.root / "processed_reads"
        processed.mkdir()
        (processed / "hifi_reads.fa").write_text(">h\nACGT\n")
        (processed / "ont_reads.fa").write_text(">o\nACGT\n")
        f.roundInput.elongation.base.out = str(self.root)
        f.roundInput.elongation.base.reads_info = {
            "working_hifi": str(self.root / "read-subtraction/hifi/filtered_hifi.fa"),
            "working_ont": str(self.root / "read-subtraction/ont/filtered_ont.fa"),
        }
        for platform in ("hifi", "ont"):
            with self.subTest(platform=platform):
                with self.assertRaises(FileNotFoundError):
                    f._get_reads_path(platform)
                with self.assertRaises(FileNotFoundError):
                    f._candidate_pool(None, platform)

    def test_tool_io_errors_propagate_outside_family_mode(self):
        f = self.finder
        f.strict_tools = False
        f.roundInput.elongation.base.edge = 20
        f.roundInput.elongation.base.kmer_filter = False
        f.roundInput.elongation.base.out = str(self.root)
        f.roundInput.elongation.base.reads_info = {
            "working_hifi": str(self.full),
            "working_ont": str(self.full),
        }
        bam = self.root / "aln.bam"
        bam.write_bytes(b"")
        f.potentialExtensionReadsAln = str(bam)

        # Direct fine-filter probe: samFilter OSError must NOT become 0 outside family mode.
        for platform in ("hifi", "ont"):
            with patch.object(f, "samFilter", side_effect=OSError("disk error")):
                with self.assertRaises(OSError):
                    f._test_params_quick(str(bam), platform, 0, 500, 10)
            with patch.object(f, "samFilter", side_effect=subprocess.CalledProcessError(1, "samtools")):
                with self.assertRaises(subprocess.CalledProcessError):
                    f._test_params_quick(str(bam), platform, 0, 500, 10)

        # minimumExtensionReads: extensionFinder OSError must propagate outside family mode.
        with (
            patch.object(f, "samFilter", return_value=["r1"]),
            patch.object(f, "extensionFinder", side_effect=OSError("bam read error")),
        ):
            (self.root / "hifi.minimumThresholdReads.left.bam").write_bytes(b"")
            with self.assertRaises(OSError):
                f.minimumExtensionReads()

        # processONTExtensionReads: binary-search samFilter OSError must propagate outside family mode.
        with (
            patch.object(f, "_single_process_minimap2", return_value=(str(bam), "cmd", "ok")),
            patch.object(f, "samFilter", side_effect=[["r1"], OSError("ont filter io error")]),
        ):
            with self.assertRaises(OSError):
                f.processONTExtensionReads()

    def test_read_store_integrity_error_propagates_outside_family_mode(self):
        from ReadStore import ReadStoreIntegrityError

        f = self.finder
        f.strict_tools = False
        f.roundInput.elongation.base.edge = 20
        f.roundInput.elongation.base.kmer_filter = False
        f.roundInput.elongation.base.family_mode = False
        f.roundInput.elongation.base.data_type = "hifi"
        f.roundInput.elongation.base.out = str(self.root)
        f.roundInput.elongation.base.reads_info = {
            "working_hifi": str(self.full),
            "working_ont": str(self.full),
        }
        bam = self.root / "aln_integrity.bam"
        bam.write_bytes(b"")
        f.potentialExtensionReadsAln = str(bam)
        err = ReadStoreIntegrityError("Closed store or changed FASTA")

        # 1. _test_params_quick must propagate ReadStoreIntegrityError (not return 0).
        for platform in ("hifi", "ont"):
            with (
                patch.object(f, "samFilter", return_value=["r1"]),
                patch.object(f, "extensionFinder", side_effect=err),
            ):
                with self.assertRaises(ReadStoreIntegrityError):
                    f._test_params_quick(str(bam), platform, 0, 500, 10)

        # 2. minimumExtensionReads must propagate ReadStoreIntegrityError (not return []).
        with (
            patch.object(f, "samFilter", return_value=["r1"]),
            patch.object(f, "extensionFinder", side_effect=err),
        ):
            (self.root / "hifi.minimumThresholdReads.left.bam").write_bytes(b"")
            with self.assertRaises(ReadStoreIntegrityError):
                f.minimumExtensionReads()

        # 3. processONTExtensionReads must propagate ReadStoreIntegrityError (not set ont_extensionReadsNum=0).
        with (
            patch.object(f, "_single_process_minimap2", return_value=(str(bam), "cmd", "ok")),
            patch.object(f, "samFilter", return_value=["r1"]),
            patch.object(f, "extensionFinder", side_effect=err),
        ):
            with self.assertRaises(ReadStoreIntegrityError):
                f.processONTExtensionReads()

        # 4. FindExtensionReads.__init__ binary search path must propagate ReadStoreIntegrityError.
        with (
            patch.object(FindExtensionReads, "minimap2", return_value=(str(bam), "cmd", "ok")),
            patch.object(FindExtensionReads, "minimumExtensionReads", return_value=None),
            patch.object(FindExtensionReads, "_binary_search_extension_reads", side_effect=err),
        ):
            with self.assertRaises(ReadStoreIntegrityError):
                FindExtensionReads(f.roundInput, [], [])

    def test_single_process_minimap2_drops_unmapped_and_stages_cleanly(self):
        from FamilyTools import _stage_bam_command

        f = self.finder
        f.strict_tools = True
        seed = self.root / "seed.fa"
        seed.write_text(">seed\n" + "ACGT" * 50 + "\n")
        f.roundInput.inputSeq = str(seed)
        f.roundInput.elongation.base.data_type = "hifi"
        bam = self.root / "hifi.potential.bam"
        for threads, expected_sam_t in [(1, 1), ("16", 4), (32, 4)]:
            f.roundInput.elongation.base.thread = threads
            captured = {}

            def fake_mapped_bam(cmd, aln, inputs):
                captured["cmd"] = cmd
                captured["aln"] = aln
                captured["inputs"] = inputs
                return 0

            with patch("FindExtensionReads.mapped_bam", side_effect=fake_mapped_bam):
                f._single_process_minimap2(str(self.full), str(bam), str(self.root / "ext.fa"))
            cmd = captured["cmd"]
            self.assertIn("--sam-hit-only", cmd)
            self.assertIn(f"samtools view -F 4 -@ {expected_sam_t} -bS >", cmd)
            staged = _stage_bam_command(cmd, bam, self.root / "pending.bam")
            self.assertIn("pending.bam", staged)
            self.assertNotIn(str(bam), staged)

    def test_samfilter_and_extension_finder_fastpath_exact_parity_and_zero_seek(self):
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        from ReadStore import FaiReadStore, ReadStoreIntegrityError

        class FakeRecord:
            def __init__(
                self,
                qname,
                seq,
                *,
                qas,
                qae,
                rs,
                re_pos,
                cigartuples,
                is_reverse=False,
                is_unmapped=False,
                mq=60,
                nm=0,
            ):
                self.query_name = qname
                self.query_sequence = seq
                self.query_length = 0 if seq is None else len(seq)
                self.query_alignment_start = qas
                self.query_alignment_end = qae
                self.query_alignment_length = qae - qas
                self.query_alignment_sequence = None if seq is None else seq[qas:qae]
                self.reference_start = rs
                self.reference_end = re_pos
                self.cigartuples = cigartuples
                self.is_reverse = is_reverse
                self.is_unmapped = is_unmapped
                self.mapping_quality = mq
                self.tags = [("NM", nm)]

            def get_tag(self, key):
                for k, v in self.tags:
                    if k == key:
                        return v
                raise KeyError(key)

        class FakeAlignmentFile:
            def __init__(self, records=None, sink=None):
                self._records = list(records or [])
                self._sink = sink if sink is not None else []

            def __iter__(self):
                return iter(self._records)

            def write(self, rec):
                self._sink.append(rec)

            def close(self):
                pass

        # Build a tiny real FaiReadStore with 5 reads (forward, reverse, hard-clipped, rejected, used).
        seed_seq = "A" * 1000
        reads_fa = self.root / "reads_fast.fa"
        seqs = {
            "pass_left_fwd": "C" * 500 + "G" * 300,      # qlen=800; align [0,500) on seed [500,1000) -> qd=0, rd=0, ext=300
            "pass_left_rev": "T" * 300 + "G" * 500,      # revcomp = C*500 + A*300; align [0,500) on seed [500,1000) -> ext=300
            "pass_hardclip": "A" * 400 + "C" * 300 + "T" * 100,  # hard-clipped BAM record -> must fall back
            "reject_short":  "A" * 500 + "G" * 5,        # ext=5 < 10 -> rejected without touching disk!
            "reject_edge":   "T" * 200 + "A" * 400 + "G" * 200,  # qd=200 > 50 -> rejected without touching disk!
            "used_read":     "C" * 500 + "G" * 300,      # already in usedReads -> rejected without touching disk!
        }
        reads_fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        ont_seed_fa = self.root / "ont_seed.fa"
        ont_seed_fa.write_text(f">ont_seed\n{seed_seq}\n")

        # 1. Verify samFilter preserves order, deduplicates O(1), and drops unmapped/low-MQ/short/high-NM.
        sf_records = [
            FakeRecord("u1", "A" * 600, qas=0, qae=600, rs=0, re_pos=600, cigartuples=[(0, 600)], is_unmapped=True),
            FakeRecord("lowmq", "A" * 600, qas=0, qae=600, rs=0, re_pos=600, cigartuples=[(0, 600)], mq=5),
            FakeRecord("r_a", "A" * 600, qas=0, qae=600, rs=0, re_pos=600, cigartuples=[(0, 600)], mq=30, nm=10),
            FakeRecord("r_b", "A" * 600, qas=0, qae=600, rs=0, re_pos=600, cigartuples=[(0, 600)], mq=30, nm=70),  # NM/L > 0.1
            FakeRecord("r_a", "A" * 600, qas=0, qae=600, rs=0, re_pos=600, cigartuples=[(0, 600)], mq=40, nm=0),
            FakeRecord("r_c", "A" * 550, qas=0, qae=550, rs=0, re_pos=550, cigartuples=[(0, 550)], mq=20, nm=5),
        ]
        sf_written = []

        def fake_af_sf(path, mode="rb", **kw):
            return FakeAlignmentFile(sf_records) if "r" in mode else FakeAlignmentFile(sink=sf_written)

        f = self.finder
        f.selectMappingQuality = 10
        f.selectAlignmentLength = 500
        f.selectNMAlignmentLengthratio = 0.1
        with patch("FindExtensionReads.AlignmentFile", side_effect=fake_af_sf):
            ids = f.samFilter("in.bam", "out.bam", file_prefix="hifi")
        self.assertEqual(ids, ["r_a", "r_c"])
        self.assertEqual([r.query_name for r in sf_written], ["r_a", "r_a", "r_c"])

        # 2. Verify extensionFinder parity (left + right, ONT seed caching, zero disk reads for rejects).
        hardclip_seq = seqs["pass_hardclip"][300:]  # 300H removed from BAM SEQ
        ext_records = [
            FakeRecord("pass_left_fwd", seqs["pass_left_fwd"], qas=0, qae=500, rs=500, re_pos=1000, cigartuples=[(0, 500), (4, 300)]),
            FakeRecord("pass_left_rev", str(Seq(seqs["pass_left_rev"]).reverse_complement()), qas=0, qae=500, rs=500, re_pos=1000, cigartuples=[(0, 500), (4, 300)], is_reverse=True),
            FakeRecord("pass_hardclip", hardclip_seq, qas=0, qae=400, rs=600, re_pos=1000, cigartuples=[(5, 300), (0, 400), (4, 100)]),
            FakeRecord("reject_short", seqs["reject_short"], qas=0, qae=500, rs=500, re_pos=1000, cigartuples=[(0, 500), (4, 5)]),
            FakeRecord("reject_edge", seqs["reject_edge"], qas=200, qae=600, rs=600, re_pos=1000, cigartuples=[(4, 200), (0, 400), (4, 200)]),
            FakeRecord("used_read", seqs["used_read"], qas=0, qae=500, rs=500, re_pos=1000, cigartuples=[(0, 500), (4, 300)]),
            FakeRecord("pass_left_fwd", seqs["pass_left_fwd"], qas=0, qae=500, rs=500, re_pos=1000, cigartuples=[(0, 500), (4, 300)]),
        ]

        import types

        fake_pysam = types.ModuleType("pysam")
        with FaiReadStore(reads_fa, directory=self.root) as store:
            plain_dict = {k: SeqRecord(Seq(v), id=k, name=k, description=k) for k, v in seqs.items()}
            for flag in ("left", "right"):
                f.roundInput.inputSeedSequence = SeqRecord(Seq(seed_seq), id="seed")
                f.roundInput.ontInputSeq = str(ont_seed_fa)
                f.roundInput.elongation.base.flag = flag
                f.roundInput.elongation.base.readsDict = store
                f.roundInput.elongation.base.ont_readsDict = store
                f.readsExtensionLength = 10
                f.extensionReadsEdge = 50
                f.usedReads = ["used_read"]
                f.strict_tools = True
                if hasattr(f, "_ont_seed_cache"):
                    delattr(f, "_ont_seed_cache")

                fast_written = []
                ref_written = []
                fast_fa = self.root / f"fast_{flag}.fa"
                ref_fa = self.root / f"ref_{flag}.fa"

                fetched_keys = []
                orig_getitem = FaiReadStore.__getitem__

                def spy_getitem(store_self, key):
                    fetched_keys.append(key)
                    return orig_getitem(store_self, key)

                def fake_af_fast(path, mode="rb", **kw):
                    return FakeAlignmentFile(ext_records) if "r" in mode else FakeAlignmentFile(sink=fast_written)

                def fake_af_ref(path, mode="rb", **kw):
                    return FakeAlignmentFile(ext_records) if "r" in mode else FakeAlignmentFile(sink=ref_written)

                fake_pysam.AlignmentFile = fake_af_fast
                with (
                    patch.dict(sys.modules, {"pysam": fake_pysam}),
                    patch.object(FaiReadStore, "__getitem__", spy_getitem),
                    patch("FindExtensionReads.SeqIO.parse", wraps=__import__("Bio").SeqIO.parse) as parse_spy,
                ):
                    fast_ids = f.extensionFinder("in.bam", "out.bam", str(fast_fa), file_prefix="ont")
                # ONT seed FASTA must be parsed ONCE, not once per read!
                self.assertEqual(parse_spy.call_count, 1)
                # Rejected non-hard-clipped reads must NEVER trigger disk reads!
                for rejected in ("reject_short", "reject_edge", "used_read"):
                    self.assertNotIn(rejected, fetched_keys)

                # Compare against plain-dict reference path (always uses calculateBoundDistance).
                f.roundInput.elongation.base.ont_readsDict = plain_dict
                fake_pysam.AlignmentFile = fake_af_ref
                with patch.dict(sys.modules, {"pysam": fake_pysam}):
                    ref_ids = f.extensionFinder("in.bam", "out.bam", str(ref_fa), file_prefix="ont")

                self.assertEqual(fast_ids, ref_ids)
                self.assertEqual(fast_fa.read_text(), ref_fa.read_text())
                self.assertEqual([r.query_name for r in fast_written], [r.query_name for r in ref_written])

            # 3. Mutated FASTA is caught by _check() even when all reads are rejected.
            f.roundInput.elongation.base.flag = "left"
            f.roundInput.elongation.base.readsDict = store
            only_reject = [ext_records[3]]
            fake_pysam.AlignmentFile = lambda path, mode="rb", **kw: (
                FakeAlignmentFile(only_reject) if "r" in mode else FakeAlignmentFile()
            )
            reads_fa.write_text(reads_fa.read_text() + ">extra\nACGT\n")
            with patch.dict(sys.modules, {"pysam": fake_pysam}):
                with self.assertRaises(ReadStoreIntegrityError):
                    f.extensionFinder("in.bam", "out.bam", str(self.root / "mut.fa"), file_prefix="hifi")

    def test_real_pysam_bam_samfilter_and_extension_finder_parity(self):
        import pysam
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        from ReadStore import FaiReadStore

        seed_seq = "A" * 1000
        reads_fa = self.root / "real_reads.fa"
        seqs = {
            "pass_fwd": "C" * 500 + "G" * 300,
            "pass_rev": "T" * 300 + "G" * 500,
            "reject_mid": "T" * 200 + "A" * 400 + "G" * 200,
            "unmapped_r": "ACGT" * 150,
        }
        reads_fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        in_bam = self.root / "real_in.bam"
        filt_bam = self.root / "real_filt.bam"
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "seed", "LN": 1000}]}

        def make_rec(name, seq, flag, ref_start, cigar, mq=60, nm=2):
            a = pysam.AlignedSegment()
            a.query_name = name
            a.query_sequence = seq
            a.flag = flag
            a.reference_id = -1 if (flag & 4) else 0
            a.reference_start = -1 if (flag & 4) else ref_start
            a.mapping_quality = 0 if (flag & 4) else mq
            if not (flag & 4):
                a.cigarstring = cigar
                a.set_tag("NM", nm)
            return a

        with pysam.AlignmentFile(str(in_bam), "wb", header=header) as out:
            out.write(make_rec("unmapped_r", seqs["unmapped_r"], 4, -1, ""))
            out.write(make_rec("pass_fwd", seqs["pass_fwd"], 0, 500, "500M300S", mq=60, nm=5))
            out.write(make_rec("pass_rev", str(Seq(seqs["pass_rev"]).reverse_complement()), 16, 500, "500M300S", mq=50, nm=3))
            out.write(make_rec("reject_mid", seqs["reject_mid"], 0, 600, "200S400M200S", mq=60, nm=0))

        f = self.finder
        f.selectMappingQuality = 0
        f.selectAlignmentLength = 400
        f.selectNMAlignmentLengthratio = 0.1
        sf_ids = f.samFilter(str(in_bam), str(filt_bam), file_prefix="hifi")
        self.assertEqual(sf_ids, ["pass_fwd", "pass_rev", "reject_mid"])

        f.roundInput.inputSeedSequence = SeqRecord(Seq(seed_seq), id="seed")
        f.roundInput.elongation.base.flag = "left"
        f.readsExtensionLength = 10
        f.extensionReadsEdge = 50
        f.usedReads = []
        f.strict_tools = True

        with FaiReadStore(reads_fa, directory=self.root) as store:
            f.roundInput.elongation.base.readsDict = store
            fetched = []
            orig_getitem = FaiReadStore.__getitem__

            def spy(s, k):
                fetched.append(k)
                return orig_getitem(s, k)

            fast_fa = self.root / "real_fast.fa"
            fast_bam = self.root / "real_fast.bam"
            with patch.object(FaiReadStore, "__getitem__", spy):
                fast_ids = f.extensionFinder(str(filt_bam), str(fast_bam), str(fast_fa), file_prefix="hifi")
            self.assertEqual(fast_ids, ["pass_fwd", "pass_rev"])
            self.assertEqual(fetched, ["pass_fwd", "pass_rev"])

            plain = {k: SeqRecord(Seq(v), id=k, name=k, description=k) for k, v in seqs.items()}
            f.roundInput.elongation.base.readsDict = plain
            ref_fa = self.root / "real_ref.fa"
            ref_bam = self.root / "real_ref.bam"
            ref_ids = f.extensionFinder(str(filt_bam), str(ref_bam), str(ref_fa), file_prefix="hifi")
            self.assertEqual(fast_ids, ref_ids)
            self.assertEqual(fast_fa.read_text(), ref_fa.read_text())

    def test_mixed_mode_lazy_ont_kmer_skips_ont_when_hifi_succeeds_and_runs_on_fallback(self):
        f = self.finder
        seed = self.root / "hifi_seed.fa"
        seed.write_text(">seed\n" + "ACGT" * 200 + "\n")
        f.roundInput.hifiInputSeq = str(seed)
        f.roundInput.inputSeq = str(seed)
        f.roundInput.elongation.base.data_type = "mixed"
        self.candidate.write_text(">c0\nACGT\n>c1\nACGT\n>c2\nACGT\n")

        # Case 1: mixed mode with hifi kmer=False, ont kmer=True -> minimap2 MUST NOT call kmerfilter at all!
        f.roundInput.elongation.base.kmer_filter = {"hifi": False, "ont": True}
        with (
            patch.object(f, "kmerfilter", side_effect=AssertionError("eager ONT scan!")) as kf,
            patch.object(f, "_get_reads_path", return_value=str(self.full)),
            patch.object(f, "_single_process_minimap2", return_value="mapped"),
        ):
            self.assertEqual(f.minimap2(), "mapped")
            self.assertEqual(kf.call_count, 0)

        # Case 2: mixed mode with hifi=True, ont=True -> minimap2 filters ONLY ('hifi',) and leaves _ont_screen_result unset.
        if hasattr(f, "_ont_screen_result"):
            delattr(f, "_ont_screen_result")
        f.roundInput.elongation.base.kmer_filter = {"hifi": True, "ont": True}
        with (
            patch.object(f, "kmerfilter_simplified_parallel", return_value=(str(self.candidate), None, {})) as ksp,
            patch.object(f, "_get_reads_path", return_value=str(self.full)),
            patch.object(f, "_single_process_minimap2", return_value="mapped"),
        ):
            self.assertEqual(f.minimap2(), "mapped")
            ksp.assert_called_once()
            self.assertEqual(ksp.call_args.kwargs.get("platforms"), ("hifi",))
            self.assertFalse(hasattr(f, "_ont_screen_result"))

        # Case 3: HiFi returned 0 reads -> processONTExtensionReads lazily runs kmerfilter(..., platforms=('ont',)) ONCE.
        with (
            patch.object(f, "kmerfilter", return_value=str(self.candidate)) as kf,
            patch.object(f, "_get_reads_path", return_value=str(self.full)),
            patch.object(f, "_single_process_minimap2", return_value="ont_mapped") as mapper,
            patch.object(f, "samFilter", return_value=[]),
        ):
            f.processONTExtensionReads()
            kf.assert_called_once_with(
                str(seed), kmer_size=f.kmer_size, kmer_num=f.kmer_num, platforms=("ont",)
            )
            self.assertEqual(mapper.call_args.args[0], str(self.candidate))
            self.assertEqual(mapper.call_args.kwargs["platform"], "ont")
