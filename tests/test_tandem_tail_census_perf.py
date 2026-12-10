"""Exhaustive bit-exact parity, fail-closed, and performance tests for TandemTail._census()."""

from collections import Counter
from pathlib import Path
import random
import shutil
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import TandemTail
from TandemTail import DNA, _census, genomic_unique, rc


def _reference_census(path, keys, chromosome=None):
    """Exact original O(|genome| * |words|) Python str.find() reference implementation (tests only)."""
    counts = Counter()
    on_target = {}
    lookup = {s: w for w in keys for s in (w, rc(w))}
    active = set(lookup)

    with Path(path).open() as f:
        buf = []
        size = 0
        carry = ""
        offset = 0
        at_line = True
        header = False
        name = None
        while True:
            chunk = f.readline(1 << 20)
            new_header = at_line and chunk.startswith(">")
            if at_line:
                header = new_header
            at_line = chunk.endswith("\n")
            if not chunk or new_header or size >= 1 << 20:
                if buf:
                    s = carry + "".join(buf)
                    start = offset - len(carry)
                    for word in tuple(active):
                        pos = s.find(word)
                        if pos >= 0:
                            key = lookup[word]
                            counts[key] += 1 + int(s.find(word, pos + 1) >= 0)
                            if chromosome is None or chromosome == name:
                                on_target[key] = (word, name, start + pos)
                            if counts[key] >= 2:
                                active.difference_update((key, rc(key)))
                    offset += size
                    carry = s[-30:]
                    buf = []
                    size = 0
                    if not active:
                        break
                if not chunk:
                    break
                if new_header:
                    carry = ""
                    offset = 0
                    name = chunk[1:].split()[0]
                    continue
            if not header:
                text = chunk.strip().upper()
                buf.append(text)
                size += len(text)

    return {w: coord for w, coord in on_target.items() if counts[w] == 1}


def _canonical_keys(words):
    return tuple(sorted({min(w, rc(w)) for w in words if len(w) == 31 and not set(w) - DNA}))


def _reference_genomic_unique(path, words, chromosome=None, *, locations=False):
    words = set(words)
    if not path or not words:
        return {} if locations else set()
    keys = _canonical_keys(words)
    unique = _reference_census(path, keys, chromosome)
    if locations:
        return {w: unique[k][1:] for w in words if (k := min(w, rc(w))) in unique and unique[k][0] == w}
    return {w for w in words if min(w, rc(w)) in unique}


def _wrap_fasta(seq, width=60):
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width)) + "\n"


def _make_dna(rng, length):
    return "".join(rng.choices("ACGT", k=length))


class TandemTailCensusParityTests(unittest.TestCase):
    def setUp(self):
        _census.cache_clear()

    def tearDown(self):
        _census.cache_clear()

    def _assert_rg_matches_reference(self, fasta_path, words, *, chromosome=None, batch_bytes=64 << 20):
        self.assertIsNotNone(shutil.which("rg"), "rg must be available in test environment")
        keys = _canonical_keys(words)
        expected = _reference_census(fasta_path, keys, chromosome)

        _census.cache_clear()
        with (
            patch.object(TandemTail, "_RG_BATCH_BYTES", batch_bytes),
            patch.object(TandemTail, "_scan_batch_rg", wraps=TandemTail._scan_batch_rg) as spy_rg,
        ):
            st = Path(fasta_path).stat()
            stamp = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
            actual = _census(str(Path(fasta_path).resolve()), stamp, keys, chromosome)
            if keys:
                self.assertGreater(spy_rg.call_count, 0, "Expected rg path to execute unconditionally")
        self.assertEqual(actual, expected)

        # Also verify public genomic_unique() in both locations=False and locations=True modes.
        for locations in (False, True):
            ref_res = _reference_genomic_unique(fasta_path, words, chromosome=chromosome, locations=locations)
            _census.cache_clear()
            with patch.object(TandemTail, "_RG_BATCH_BYTES", batch_bytes):
                rg_res = genomic_unique(fasta_path, words, chromosome=chromosome, locations=locations)
            self.assertEqual(rg_res, ref_res, f"Mismatch for chromosome={chromosome!r}, locations={locations}")
        return actual

    def test_no_python_fallback_path_exists(self):
        """Production TandemTail must not retain any silent O(|genome| * |words|) Python fallback."""
        self.assertFalse(hasattr(TandemTail, "_scan_block_python"))
        self.assertFalse(hasattr(TandemTail, "_RG_MIN_WORDS"))
        self.assertFalse(hasattr(TandemTail, "_RG_MIN_BYTES"))

    def test_overlapping_distinct_and_chain_31mers(self):
        """Overlapping distinct 31-mers sharing 30 bp: both unique, one repeated, and long chain."""
        rng = random.Random(101)
        seq = _make_dna(rng, 2500)
        w1 = seq[100:131]
        w2 = seq[101:132]
        chain = [seq[500 + i : 531 + i] for i in range(40)]
        seq_full = seq + "N" * 50 + w2 + "N" * 50 + rc(chain[17]) + "N" * 50
        words = {w1, w2, *chain, rc(chain[5])}

        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "overlap.fa"
            fa.write_text(">chr1\n" + _wrap_fasta(seq_full, 60))
            res = self._assert_rg_matches_reference(fa, words)
            self.assertIn(min(w1, rc(w1)), res)
            self.assertNotIn(min(w2, rc(w2)), res)
            self.assertNotIn(min(chain[17], rc(chain[17])), res)
            self.assertIn(min(chain[0], rc(chain[0])), res)
            self.assertIn(min(chain[39], rc(chain[39])), res)

    def test_self_overlapping_tandem_31mers(self):
        """Self-overlapping homopolymers, dinucleotides, and trinucleotides must count >= 2 and exclude."""
        rng = random.Random(202)
        flank_a = _make_dna(rng, 500)
        flank_b = _make_dna(rng, 500)
        flank_c = _make_dna(rng, 500)
        flank_d = _make_dna(rng, 500)
        homo32 = "A" * 32
        dinuc = "AT" * 16 + "A"
        trinuc = "ACG" * 11 + "A"
        exact31_homo = "C" * 31
        seq = flank_a + homo32 + flank_b + dinuc + flank_c + trinuc + flank_d + exact31_homo + _make_dna(rng, 400)

        w_homo = "A" * 31
        w_dinuc = ("AT" * 16)[:31]
        w_trinuc = ("ACG" * 11)[:31]
        w_uniq = flank_a[50:81]
        words = {w_homo, w_dinuc, w_trinuc, exact31_homo, w_uniq}

        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "tandem.fa"
            fa.write_text(">chrT\n" + _wrap_fasta(seq, 60))
            res = self._assert_rg_matches_reference(fa, words)
            self.assertNotIn(min(w_homo, rc(w_homo)), res)
            self.assertNotIn(min(w_dinuc, rc(w_dinuc)), res)
            self.assertNotIn(min(w_trinuc, rc(w_trinuc)), res)
            self.assertIn(min(exact31_homo, rc(exact31_homo)), res)
            self.assertIn(min(w_uniq, rc(w_uniq)), res)

    def test_line_wraps_and_1mib_block_boundary_carry_invariant(self):
        """31-mers crossing 60-bp wraps and 1 MiB chunk boundaries must be counted exactly once."""
        rng = random.Random(303)
        seq = _make_dna(rng, (2 << 20) + 200_000)
        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "boundary.fa"
            fa.write_text(">chrB\n" + _wrap_fasta(seq, 60))

            blocks = list(TandemTail._iter_fasta_blocks(str(fa)))
            self.assertGreaterEqual(len(blocks), 3)
            split1 = len(blocks[0][2])
            split2 = blocks[1][1] + len(blocks[1][2])
            self.assertEqual(blocks[1][1], split1 - 30)

            words = set()
            for center in (60, split1, split2):
                for off in range(center - 35, center + 5):
                    words.add(seq[off : off + 31])
            dup_word = seq[split1 - 15 : split1 + 16]
            with fa.open("a") as f:
                f.write(">chrB2\n" + _wrap_fasta("N" * 100 + dup_word + "N" * 100, 60))

            res = self._assert_rg_matches_reference(fa, words)
            self.assertNotIn(min(dup_word, rc(dup_word)), res)
            for center in (60, split1, split2):
                for off in range(center - 35, center + 5):
                    w = seq[off : off + 31]
                    if w == dup_word:
                        continue
                    k = min(w, rc(w))
                    self.assertIn(k, res, f"Boundary 31-mer at offset {off} missed or double-counted")
                    self.assertEqual(res[k], (w, "chrB", off))

    def test_forward_and_rc_same_block_overlapping_and_cross_chr(self):
        """Forward + RC in the same block (disjoint & overlapping) and across chromosomes must be excluded."""
        rng = random.Random(404)
        base1 = _make_dna(rng, 2000)
        base2 = _make_dna(rng, 2000)

        w_same_disjoint = base1[100:131]
        pal16 = "ACGTACGT" + rc("ACGTACGT")
        x15 = "AAAGGGCCCTTTACG"
        w_same_overlap = x15 + pal16
        combined_ov = x15 + pal16 + rc(x15)
        self.assertEqual(combined_ov[:31], w_same_overlap)
        self.assertEqual(combined_ov[15:46], rc(w_same_overlap))

        w_cross_chr = base1[500:531]
        w_unique_fwd = base1[900:931]
        w_unique_rc_query = rc(base1[1200:1231])

        chr1 = base1 + "N" * 40 + rc(w_same_disjoint) + "N" * 40 + combined_ov + "N" * 40
        chr2 = base2 + "N" * 40 + rc(w_cross_chr) + "N" * 40

        words = {w_same_disjoint, w_same_overlap, w_cross_chr, w_unique_fwd, w_unique_rc_query}
        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "strands.fa"
            fa.write_text(">chr1\n" + _wrap_fasta(chr1) + ">chr2\n" + _wrap_fasta(chr2))
            res = self._assert_rg_matches_reference(fa, words)
            self.assertNotIn(min(w_same_disjoint, rc(w_same_disjoint)), res)
            self.assertNotIn(min(w_same_overlap, rc(w_same_overlap)), res)
            self.assertNotIn(min(w_cross_chr, rc(w_cross_chr)), res)
            self.assertIn(min(w_unique_fwd, rc(w_unique_fwd)), res)
            self.assertIn(min(w_unique_rc_query, rc(w_unique_rc_query)), res)

            _census.cache_clear()
            locs = genomic_unique(fa, words, locations=True)
            present = genomic_unique(fa, words, locations=False)
            self.assertEqual(locs, {w_unique_fwd: ("chr1", 900)})
            self.assertEqual(present, {w_unique_fwd, w_unique_rc_query})

    def test_chromosome_filtering_semantics(self):
        """Verify chromosome=<name> filtering: target-only, other-only, target+other, absent."""
        rng = random.Random(505)
        chr1 = _make_dna(rng, 2000)
        chr2 = _make_dna(rng, 2000)
        w_chr1_only = chr1[100:131]
        w_chr2_only = chr2[200:231]
        w_both = chr1[400:431]
        chr2 = chr2[:800] + w_both + chr2[831:]
        w_absent = _make_dna(rng, 31)
        words = {w_chr1_only, w_chr2_only, w_both, w_absent}

        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "chrs.fa"
            fa.write_text(">chr1 desc\n" + _wrap_fasta(chr1) + ">chr2 desc\n" + _wrap_fasta(chr2))
            res_all = self._assert_rg_matches_reference(fa, words, chromosome=None)
            self.assertIn(min(w_chr1_only, rc(w_chr1_only)), res_all)
            self.assertIn(min(w_chr2_only, rc(w_chr2_only)), res_all)
            self.assertNotIn(min(w_both, rc(w_both)), res_all)

            res_chr1 = self._assert_rg_matches_reference(fa, words, chromosome="chr1")
            self.assertEqual(list(res_chr1.keys()), [min(w_chr1_only, rc(w_chr1_only))])

            res_chr2 = self._assert_rg_matches_reference(fa, words, chromosome="chr2")
            self.assertEqual(list(res_chr2.keys()), [min(w_chr2_only, rc(w_chr2_only))])

    def test_early_repeat_elimination_and_early_stop_across_batches(self):
        """Batch 1 drops repeat words (shrinking pattern file); empty active stops reading later batches."""
        rng = random.Random(606)
        rep1 = _make_dna(rng, 31)
        rep2 = _make_dna(rng, 31)
        uniq = _make_dna(rng, 31)

        c1 = (
            _make_dna(rng, 1000)
            + rep1
            + _make_dna(rng, 1000)
            + rep1
            + _make_dna(rng, 1000)
            + rep2
            + _make_dna(rng, 1000)
            + rc(rep2)
            + _make_dna(rng, 4000)
        )
        others = [_make_dna(rng, 8000) for _ in range(5)]
        others[2] = others[2][:1000] + uniq + others[2][1031:]

        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "batches.fa"
            lines = [">c1\n", _wrap_fasta(c1)]
            for idx, seq in enumerate(others, 2):
                lines.extend([f">c{idx}\n", _wrap_fasta(seq)])
            fa.write_text("".join(lines))

            written_sizes = []
            orig_write = TandemTail._write_patterns_file

            def spy_write(pat_path, active):
                written_sizes.append(len(active))
                return orig_write(pat_path, active)

            _census.cache_clear()
            with (
                patch.object(TandemTail, "_RG_BATCH_BYTES", 4096),
                patch.object(TandemTail, "_write_patterns_file", side_effect=spy_write),
            ):
                res = genomic_unique(fa, {rep1, rep2, uniq}, locations=True)
            self.assertEqual(res, {uniq: ("c4", 1000)})
            self.assertEqual(written_sizes, [6, 2])

            batches_scanned = []
            orig_scan = TandemTail._scan_batch_rg

            def spy_scan(*args, **kwargs):
                batches_scanned.append(len(args[2]))
                return orig_scan(*args, **kwargs)

            _census.cache_clear()
            with (
                patch.object(TandemTail, "_RG_BATCH_BYTES", 4096),
                patch.object(TandemTail, "_scan_batch_rg", side_effect=spy_scan),
            ):
                res_empty = genomic_unique(fa, {rep1, rep2}, locations=False)
            self.assertEqual(res_empty, set())
            self.assertEqual(len(batches_scanned), 1, "Should stop immediately after batch 1 exhausts active words")

    def test_fail_closed_when_rg_missing_or_failing(self):
        """Missing rg binary, non-0/1 exit, launch/close OSError, early BrokenPipe, or bad stdout must fail closed."""
        rng = random.Random(707)
        seq = _make_dna(rng, 5000)
        words = {seq[i : i + 31] for i in range(100, 1000, 37)}

        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "failclosed.fa"
            fa.write_text(">chrF\n" + _wrap_fasta(seq))

            # 1) rg missing -> FileNotFoundError
            _census.cache_clear()
            with patch.object(TandemTail.shutil, "which", return_value=None):
                with self.assertRaisesRegex(FileNotFoundError, "ripgrep"):
                    genomic_unique(fa, words, locations=True)

            # 2) rg exits with code 2 -> RuntimeError
            fake_rg = Path(d) / "broken_rg"
            fake_rg.write_text("#!/bin/sh\necho 'simulated rg failure' >&2\nexit 2\n")
            fake_rg.chmod(0o755)
            _census.cache_clear()
            with patch.object(TandemTail.shutil, "which", return_value=str(fake_rg)):
                with self.assertRaisesRegex(RuntimeError, "simulated rg failure"):
                    genomic_unique(fa, words, locations=True)

            # 3) Popen raises OSError -> RuntimeError
            _census.cache_clear()
            with patch.object(TandemTail.subprocess, "Popen", side_effect=OSError("exec failed")):
                with self.assertRaisesRegex(RuntimeError, "Failed to launch rg"):
                    genomic_unique(fa, words, locations=True)

            # 4) Malformed stdout cases (P2-1): 1-field, 2-field, non-digit coords, wrong payload length
            malformed_cases = [
                ("bad_1field", "not_valid_format", "Unexpected rg output"),
                ("bad_2field", "1:0", "Unexpected rg output"),
                ("bad_space_coord", " 1:0:" + "A" * 31, "Unexpected rg output"),
                ("bad_plus_coord", "+1:0:" + "A" * 31, "Unexpected rg output"),
                ("bad_underscore_coord", "1:1_0:" + "A" * 31, "Unexpected rg output"),
                ("bad_short_payload", "1:0:ACGT", "Unexpected rg match payload length"),
                ("bad_long_payload", "1:0:" + "A" * 32, "Unexpected rg match payload length"),
            ]
            for name, line, pattern in malformed_cases:
                with self.subTest(malformed=name):
                    script = Path(d) / f"{name}_rg"
                    script.write_text(f"#!/bin/sh\nprintf '%s\\n' '{line}'\nexit 0\n")
                    script.chmod(0o755)
                    _census.cache_clear()
                    with patch.object(TandemTail.shutil, "which", return_value=str(script)):
                        with self.assertRaisesRegex(RuntimeError, pattern):
                            genomic_unique(fa, words, locations=True)

            # 5) P1-1: Early stdin close + exit 0 on a 300 KiB batch containing a duplicate 31-mer
            #    must fail closed rather than falsely certifying uniqueness from a truncated scan.
            big_seq = list(_make_dna(rng, 300_000))
            dup_word = _make_dna(rng, 31)
            big_seq[100:131] = list(dup_word)
            big_seq[250_000:250_031] = list(dup_word)
            big_fa = Path(d) / "big_early_close.fa"
            big_fa.write_text(">chrBig\n" + _wrap_fasta("".join(big_seq)))

            early_ok_rg = Path(d) / "early_ok_rg"
            early_ok_rg.write_text(
                f"#!/bin/sh\nexec 0<&-\nprintf '1:100:%s\\n' '{dup_word}'\nexit 0\n"
            )
            early_ok_rg.chmod(0o755)
            _census.cache_clear()
            with patch.object(TandemTail.shutil, "which", return_value=str(early_ok_rg)):
                with self.assertRaisesRegex(RuntimeError, "closed stdin early"):
                    genomic_unique(big_fa, {dup_word}, locations=False)

            # 6) P1-1: Early stdin close + exit 2 on 300 KiB batch must report primary stderr/exit error.
            early_fail_rg = Path(d) / "early_fail_rg"
            early_fail_rg.write_text(
                "#!/bin/sh\nexec 0<&-\necho 'early fatal rg error' >&2\nexit 2\n"
            )
            early_fail_rg.chmod(0o755)
            _census.cache_clear()
            with patch.object(TandemTail.shutil, "which", return_value=str(early_fail_rg)):
                with self.assertRaisesRegex(RuntimeError, "exit 2.*early fatal rg error"):
                    genomic_unique(big_fa, {dup_word}, locations=False)

            # 7) P1-1: Non-pipe OSError during proc.stdin.close() flush must fail closed.
            orig_popen = TandemTail.subprocess.Popen

            class _CloseFailStdin:
                def __init__(self, inner):
                    self._inner = inner

                def write(self, data):
                    return self._inner.write(data)

                def flush(self):
                    return self._inner.flush()

                def close(self):
                    self._inner.close()
                    raise OSError("simulated close flush EIO")

            def _popen_close_fail(*args, **kwargs):
                proc = orig_popen(*args, **kwargs)
                proc.stdin = _CloseFailStdin(proc.stdin)
                return proc

            _census.cache_clear()
            with patch.object(TandemTail.subprocess, "Popen", side_effect=_popen_close_fail):
                with self.assertRaisesRegex(RuntimeError, "simulated close flush EIO"):
                    genomic_unique(fa, words, locations=True)

    def test_no_pipe_deadlock_on_large_stderr_and_wrapper_parse_error(self):
        """P1-2: >128 KiB stderr output and non-exec wrapper grandchild >128 KiB stdout on parse_error must not deadlock."""
        rng = random.Random(708)
        seq = _make_dna(rng, 4000)
        words = {seq[i : i + 31] for i in range(100, 700, 41)}

        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "deadlock.fa"
            fa.write_text(">chrD\n" + _wrap_fasta(seq))

            # 1) >128 KiB stderr before closing stdout (exits 2)
            loud_err_rg = Path(d) / "loud_err_rg"
            loud_err_rg.write_text(
                f"#!{sys.executable}\n"
                "import sys\n"
                "sys.stderr.write('ERR_START:' + 'E' * 160000 + '\\n')\n"
                "sys.stderr.flush()\n"
                "sys.exit(2)\n"
            )
            loud_err_rg.chmod(0o755)
            _census.cache_clear()
            t0 = time.perf_counter()
            with patch.object(TandemTail.shutil, "which", return_value=str(loud_err_rg)):
                with self.assertRaisesRegex(RuntimeError, "exit 2.*ERR_START"):
                    genomic_unique(fa, words, locations=True)
            self.assertLess(time.perf_counter() - t0, 5.0, "Large stderr should drain concurrently without stalling")

            # 2) Non-exec /bin/sh wrapper spawning grandchild that emits malformed line + >128 KiB stdout
            grandchild = Path(d) / "grandchild.py"
            grandchild.write_text(
                "import sys\n"
                "try:\n"
                "    sys.stdout.write('malformed_header\\n')\n"
                "    sys.stdout.flush()\n"
                "    sys.stdout.write('X' * 200000 + '\\n')\n"
                "    sys.stdout.flush()\n"
                "except BrokenPipeError:\n"
                "    pass\n"
            )
            wrapper_rg = Path(d) / "wrapper_rg"
            wrapper_rg.write_text(f"#!/bin/sh\n'{sys.executable}' '{grandchild}'\n")
            wrapper_rg.chmod(0o755)
            _census.cache_clear()
            t1 = time.perf_counter()
            with patch.object(TandemTail.shutil, "which", return_value=str(wrapper_rg)):
                with self.assertRaisesRegex(RuntimeError, "Unexpected rg output"):
                    genomic_unique(fa, words, locations=True)
            self.assertLess(time.perf_counter() - t1, 5.0, "Wrapper grandchild stdout must not deadlock on parse_error")

    def test_fail_closed_when_baseline_modified_mid_census(self):
        """Modifying baseline FASTA during census must raise ValueError."""
        rng = random.Random(808)
        seq = _make_dna(rng, 3000)
        words = {seq[i : i + 31] for i in range(50, 900, 40)}

        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "mutating.fa"
            fa.write_text(">chrM\n" + _wrap_fasta(seq))
            orig_scan = TandemTail._scan_batch_rg

            def mutate_during_scan(*args, **kwargs):
                res = orig_scan(*args, **kwargs)
                with fa.open("a") as f:
                    f.write(">extra\n" + "A" * 60 + "\n")
                return res

            _census.cache_clear()
            with patch.object(TandemTail, "_scan_batch_rg", side_effect=mutate_during_scan):
                with self.assertRaisesRegex(ValueError, "Baseline changed during locus census"):
                    genomic_unique(fa, words)

    def test_non_ascii_nul_crlf_lowercase_and_short_contigs_edge_cases(self):
        """Malformed non-ASCII lines, NUL bytes, CRLF, lowercase, empty lines, short contigs must match exactly via rg."""
        rng = random.Random(909)
        part1 = _make_dna(rng, 400)
        part2 = _make_dna(rng, 400)
        part3 = _make_dna(rng, 400)
        w1 = part1[50:81]
        w2 = part2[100:131]
        w3 = part3[200:231]
        words = {w1, w2, w3, rc(part1[150:181])}

        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "edge.fa"
            content = (
                ">tiny\r\nACGTACGT\r\n\r\n"
                ">nonascii\n" + part1[:20] + "éß中" + part1[20:].lower() + "\n"
                ">with_nul\n" + part2[:40] + "\x00" + part2[40:] + "\r\n"
                ">normal\n" + _wrap_fasta(part3.lower(), 50)
            )
            fa.write_bytes(content.encode("utf-8"))

            res = self._assert_rg_matches_reference(fa, words)
            k1 = min(w1, rc(w1))
            self.assertEqual(res[k1][1], "nonascii")
            # "éß中".upper() == "ÉSS中" (4 chars), shifting part1[50:] by +4 chars -> 54.
            self.assertEqual(res[k1][2], 54)

    def test_empty_and_invalid_words(self):
        """Empty or invalid-length / N-containing words must return empty cleanly."""
        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "small.fa"
            fa.write_text(">c1\n" + "ACGT" * 20 + "\n")
            self.assertEqual(genomic_unique(fa, set()), set())
            self.assertEqual(genomic_unique(fa, set(), locations=True), {})
            self.assertEqual(genomic_unique(fa, {"ACGT", "A" * 30 + "N"}), set())
            self.assertEqual(genomic_unique(fa, {"ACGT", "A" * 30 + "N"}, locations=True), {})

    def test_micro_benchmark_16mib_200_words_exact_and_fast(self):
        """Synthetic 16 MiB genome x 200 31-mers (400 strands): exact parity and large speedup."""
        rng = random.Random(2026)
        blocks = [_make_dna(rng, 1 << 20) for _ in range(16)]
        words = set()
        for i in range(40):
            rep = _make_dna(rng, 31)
            words.add(rep)
            p0 = 500 + i * 500
            blocks[0] = blocks[0][:p0] + rep + blocks[0][p0 + 31 :]
            blocks[8] = blocks[8][:p0] + (rc(rep) if i % 2 else rep) + blocks[8][p0 + 31 :]
        for i in range(160):
            b = i % 16
            pos = 50_000 + (i * 4099) % ((1 << 20) - 60_000)
            words.add(blocks[b][pos : pos + 31])

        with tempfile.TemporaryDirectory() as d:
            fa = Path(d) / "bench_16mib.fa"
            with fa.open("w") as f:
                for c in range(4):
                    f.write(f">chr{c + 1}\n")
                    for j in range(4):
                        seq = blocks[c * 4 + j]
                        f.write("\n".join(seq[k : k + 80] for k in range(0, len(seq), 80)) + "\n")

            keys = _canonical_keys(words)
            t0 = time.perf_counter()
            ref_res = _reference_census(fa, keys, None)
            dt_ref = time.perf_counter() - t0

            _census.cache_clear()
            st = fa.stat()
            stamp = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
            t1 = time.perf_counter()
            fast_res = _census(str(fa.resolve()), stamp, keys, None)
            dt_fast = time.perf_counter() - t1

            self.assertEqual(fast_res, ref_res)
            self.assertEqual(len(fast_res), 160)
            self.assertLess(dt_fast, dt_ref / 5.0, f"Expected >=5x speedup, got ref={dt_ref:.3f}s fast={dt_fast:.3f}s")


if __name__ == "__main__":
    unittest.main()
