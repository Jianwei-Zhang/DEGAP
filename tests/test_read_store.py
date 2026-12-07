import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import ReadStore
from ReadStore import (
    FaiReadStore,
    ReadStoreIntegrityError,
    fasta_stats,
    iter_fasta_range,
    plan_fai_ranges,
)
from TelSeekerPart1 import TeloReadsExtractor


class ReadStoreTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.fa = self.root / "library.fa"
        self.index = self.root / "scratch"
        self.index.mkdir()

    def test_roundtrip_built_and_supplied_fai(self):
        for newline in (b"\n", b"\r\n"):
            for lines in ([b"ACGTTA"], [b"AC", b"GT", b"TA"]):
                self.fa.write_bytes(newline.join([b">x variable description", *lines, b">b", b"C"]))
                with FaiReadStore(self.fa, directory=self.index) as store:
                    self.assertEqual(list(store.keys()), ["x", "b"])
                    self.assertIn("x", store)
                    record = store["x"]
                    self.assertEqual(
                        (record.id, record.name, record.description, str(record.seq)),
                        ("x", "x", "x variable description", "ACGTTA"),
                    )
                fai = self.index / "library.fa.fai"
                self.assertFalse(Path(str(self.fa) + ".fai").exists())
                ranges = plan_fai_ranges(self.fa, fai_path=fai, records_per_range=1)
                self.assertEqual(len(ranges), 2)
                self.assertEqual([r[3] for r in ranges], [1, 1])
                self.assertEqual(ranges[0][2], ranges[1][1])
                self.assertEqual(
                    list(iter_fasta_range(self.fa, *ranges[0][1:3])), [("x", record.description, "ACGTTA")]
                )
                with FaiReadStore(self.fa, fai_path=fai) as store:
                    self.assertEqual(str(store["b"].seq), "C")

    def test_uneven_empty_edge_duplicate_and_invalid_fai(self):
        self.fa.write_text(">a\nAA\nC\nGGG\n>b\n>c\nT\n")
        with FaiReadStore(self.fa, directory=self.index) as s:
            self.assertEqual([str(s[k].seq) for k in s], ["AACGGG", "", "T"])
        self.assertFalse((self.index / "library.fa.fai").exists())
        self.assertEqual(list(iter_fasta_range(self.fa, 0, 0)), [])
        with self.assertRaises(ValueError):
            list(iter_fasta_range(self.fa, 1, 4))
        self.fa.write_text(">a\nC\n>a other\nT\n")
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            FaiReadStore(self.fa, directory=self.index)
        self.fa.write_text(">a\nACGT\n")
        Path(str(self.fa) + ".fai").write_text("a\t4\t2\t4\t5\n")
        with self.assertRaises(ValueError):
            FaiReadStore(self.fa)

    def test_threads_bounded_fd_cached_mutation_and_swap(self):
        self.fa.write_text("".join(f">k{i}\nACGT\n" for i in range(80)))

        def fd():
            names = []
            for item in Path("/proc/self/fd").iterdir():
                try:
                    names.append(os.readlink(item))
                except FileNotFoundError:
                    pass  # the directory listing itself owned a transient fd
            return sum(name.startswith(str(self.root) + "/") for name in names)

        before = fd()
        with FaiReadStore(self.fa, cache_bytes=700, directory=self.index) as s:
            with ThreadPoolExecutor(12) as workers:
                self.assertTrue(
                    all(workers.map(lambda i: str(s["k" + str(i % 80)].seq) == "ACGT", range(2400)))
                )
            self.assertLessEqual(fd(), before + 1)
            self.assertLessEqual(s._used, 700)
            replacement = self.root / "new.fa"
            shutil.copy2(self.fa, replacement)
            os.replace(replacement, self.fa)
            with self.assertRaises(ValueError):
                s["k79"]
        self.assertEqual(before, fd())
        with FaiReadStore(self.fa, directory=self.index) as s:
            s["k0"]
            self.fa.write_bytes(b"")
            with self.assertRaises(ValueError):
                s["k0"]
        self.assertEqual(plan_fai_ranges(self.fa, directory=self.index), [])

    @unittest.skipUnless(shutil.which("seqkit") and shutil.which("parallel"), "native physical shard parity")
    def test_tel_range_vs_seqkit_physical_exact(self):
        outputs = []
        for layout in ("physical", "logical"):
            root = self.root / layout
            (root / "processed_reads").mkdir(parents=True)
            for kind in ("hifi", "ont"):
                fa = root / "processed_reads" / (kind + "_reads.fa")
                fa.write_text(
                    "".join(
                        f">{kind}_{i} description {i}\n{seq}\n"
                        for i, seq in enumerate(
                            ["TTAGGG" * 12, "A" * 100, "CCCTAA" * 8 + "A" * 80, "A" * 80 + "TTAGGG" * 8]
                        )
                    )
                )
                with FaiReadStore(fa, directory=fa.parent):
                    pass
                if layout == "physical":
                    subprocess.run(
                        [
                            "seqkit",
                            "split",
                            str(fa),
                            "--by-size",
                            "2",
                            "-w",
                            "0",
                            "-O",
                            str(root / (kind + "_reads_part")),
                        ],
                        check=True,
                    )
            extractor = TeloReadsExtractor(str(root), "TTAGGG", threads=2, tel_n=5, tel_r=0.6)
            extractor.run()
            outputs.append(
                (
                    extractor.stats,
                    {p.name: p.read_bytes() for p in Path(extractor.telo_reads_dir).glob("*.fa")},
                )
            )
            if layout == "logical":
                self.assertFalse(list(root.glob("*_reads_part")))
        self.assertEqual(outputs[0], outputs[1])
        self.assertEqual(outputs[0][0]["total_reads"], 8)

    def test_bare_cr_rejected_explicitly(self):
        self.fa.write_bytes(b">a\rAC\r>b\rGT\r")
        with self.assertRaisesRegex(ValueError, "Bare carriage return"):
            FaiReadStore(self.fa, directory=self.index)
        with self.assertRaisesRegex(ValueError, "Bare carriage return"):
            list(iter_fasta_range(self.fa, 0, self.fa.stat().st_size))
        self.fa.write_bytes(b">a\nAC\rGT\n")
        with self.assertRaisesRegex(ValueError, "Bare carriage return"):
            FaiReadStore(self.fa, directory=self.index)
        with self.assertRaisesRegex(ValueError, "Bare carriage return"):
            list(iter_fasta_range(self.fa, 0, self.fa.stat().st_size))

    def test_in_place_same_size_restored_mtime_and_symlink_repoint_fail_closed(self):
        self.fa.write_bytes(b">a\nAC\n>b\nGT\n")
        with FaiReadStore(self.fa, directory=self.index) as store:
            self.assertEqual(str(store["a"].seq), "AC")  # cached
            stamp = self.fa.stat()
            self.fa.write_bytes(b">a\nTT\n>b\nAA\n")
            os.utime(self.fa, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
            with self.assertRaises(ValueError):
                store["a"]  # cached lookup must fail closed
            with self.assertRaises(ValueError):
                store["b"]  # uncached lookup must fail closed
            with self.assertRaises(ValueError):
                store.record_length("a")
        # Symlink repointing must also fail via lstat fence.
        other = self.root / "other.fa"
        other.write_bytes(b">a\nGG\n>b\nCC\n")
        link = self.root / "alias.fa"
        link.symlink_to(self.fa)
        with FaiReadStore(link, directory=self.index) as store:
            self.assertEqual(str(store["a"].seq), "TT")
            link.unlink()
            link.symlink_to(other)
            with self.assertRaises(ValueError):
                store["a"]

    def test_forged_fai_over_irregular_wrapping_rejected(self):
        self.fa.write_bytes(b">a\nAAA\nC\nGGG\nT\n")
        fai = Path(str(self.fa) + ".fai")
        # Forged 2-base/3-byte FAI matches first/last record boundaries but violates interior 3/1/3/1 wrapping.
        fai.write_text("a\t8\t3\t2\t3\n")
        with self.assertRaisesRegex(ValueError, "line geometry"):
            FaiReadStore(self.fa)
        # Without the forged FAI, irregular wrapping falls back to exact per-record spans and publishes no FAI.
        fai.unlink()
        with FaiReadStore(self.fa, directory=self.index) as store:
            self.assertEqual(str(store["a"].seq), "AAACGGGT")
        self.assertFalse((self.index / "library.fa.fai").exists())
        # Forged 1-line FAI claiming 7 bases over embedded newline is also rejected.
        self.fa.write_bytes(b">a\nAAA\nGGG\n")
        fai.write_text("a\t7\t3\t7\t8\n")
        with self.assertRaisesRegex(ReadStoreIntegrityError, "sequence content"):
            FaiReadStore(self.fa)

    def test_deleted_file_raises_read_store_integrity_error_chained_from_oserror(self):
        self.fa.write_bytes(b">a\nACGT\n")
        with FaiReadStore(self.fa, directory=self.index) as store:
            self.fa.unlink()
            with self.assertRaises(ReadStoreIntegrityError) as ctx:
                store["a"]
            self.assertIsInstance(ctx.exception.__cause__, OSError)

    def test_large_fai_open_is_bounded_and_authenticates_interior_geometry_on_read(self):
        # Simulate a >4 MiB library by lowering the threshold cleanly without large /tmp writes.
        records = []
        for i in range(20):
            if i == 10:
                records.append((f"r{i}", b"AAA\nC\nGGG\nT\n", 8, 2, 3))  # forged 2/3 over 3/1/3/1
            else:
                seq = b"ACGT" * 200
                records.append((f"r{i}", seq + b"\n", len(seq), len(seq), len(seq) + 1))

        # First: valid large library opens with bounded spot-checks (<= 8 body validations, not 20).
        valid_fa = self.root / "large_valid.fa"
        valid_fai = Path(str(valid_fa) + ".fai")
        off = 0
        fa_chunks, fai_lines = [], []
        for i in range(20):
            hdr = f">r{i}\n".encode()
            body = (b"ACGT" * 200) + b"\n"
            seq_off = off + len(hdr)
            fa_chunks.append(hdr + body)
            fai_lines.append(f"r{i}\t800\t{seq_off}\t800\t801\n")
            off += len(hdr) + len(body)
        valid_fa.write_bytes(b"".join(fa_chunks))
        valid_fai.write_text("".join(fai_lines))

        real_validate = ReadStore._validate_fai_record_body
        with (
            patch.object(ReadStore, "_FULL_FAI_VALIDATE_MAX_BYTES", 1024),
            patch.object(ReadStore, "_validate_fai_record_body", wraps=real_validate) as spy,
        ):
            with FaiReadStore(valid_fa) as store:
                self.assertEqual(len(store), 20)
                self.assertLessEqual(spy.call_count, 8)
                self.assertEqual(len(store["r10"].seq), 800)

        # Second: large library with forged interior .fai on middle record r10 rejects on read.
        forged_fa = self.root / "large_forged.fa"
        forged_fai = Path(str(forged_fa) + ".fai")
        off = 0
        fa_chunks, fai_lines = [], []
        for key, body, n, bases, width in records:
            hdr = f">{key}\n".encode()
            seq_off = off + len(hdr)
            fa_chunks.append(hdr + body)
            fai_lines.append(f"{key}\t{n}\t{seq_off}\t{bases}\t{width}\n")
            off += len(hdr) + len(body)
        forged_fa.write_bytes(b"".join(fa_chunks))
        forged_fai.write_text("".join(fai_lines))

        with patch.object(ReadStore, "_FULL_FAI_VALIDATE_MAX_BYTES", 1024):
            with FaiReadStore(forged_fa) as store:
                self.assertEqual(len(store["r0"].seq), 800)
                self.assertEqual(len(store["r19"].seq), 800)
                with self.assertRaisesRegex(ReadStoreIntegrityError, "line geometry"):
                    store["r10"]

    def test_fasta_stats_never_writes_to_tempdir_and_matches_fai(self):
        external_dir = self.root / "external_ro"
        external_dir.mkdir()
        fa = external_dir / "reads.fa"
        fa.write_bytes(b">a\nACGTAC\n>b desc\nTT\nGG\n>c\n" + b"A" * 100 + b"\n")

        with (
            patch.object(ReadStore.tempfile, "TemporaryDirectory", side_effect=AssertionError("no /tmp dir")),
            patch.object(ReadStore.tempfile, "NamedTemporaryFile", side_effect=AssertionError("no /tmp file")),
        ):
            streamed = fasta_stats(fa)
        self.assertEqual(list(external_dir.iterdir()), [fa])
        self.assertEqual(streamed["Number"], 3)
        self.assertEqual(streamed["TolalLenth"], 110)
        self.assertEqual(streamed["MinLength"], 4)
        self.assertEqual(streamed["MaxLength"], 100)
        self.assertEqual(streamed["SeedLength"], 200)

        # Build a valid .fai in self.index and confirm fasta_stats matches identically with zero temp files.
        with FaiReadStore(fa, directory=self.index):
            pass
        with (
            patch.object(ReadStore.tempfile, "TemporaryDirectory", side_effect=AssertionError("no /tmp dir")),
            patch.object(ReadStore.tempfile, "NamedTemporaryFile", side_effect=AssertionError("no /tmp file")),
        ):
            indexed = fasta_stats(fa, directory=self.index)
        self.assertEqual(indexed, streamed)

        # Bare CR in an unindexed FASTA is rejected by streaming fasta_stats.
        cr_fa = external_dir / "bad_cr.fa"
        cr_fa.write_bytes(b">a\rAC\r>b\rGT\r")
        with self.assertRaisesRegex(ReadStoreIntegrityError, "Bare carriage return"):
            fasta_stats(cr_fa)
