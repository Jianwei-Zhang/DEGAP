"""Read-only, record-addressed FASTA access. Offsets are always binary offsets."""

import os
import tempfile
from collections import OrderedDict
from collections.abc import Mapping
from pathlib import Path
from threading import RLock
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def identity(st):
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns


def _header(line):
    if not line.startswith(b">"):
        raise ValueError("Not a FASTA header boundary")
    desc = line[1:].rstrip().decode()
    if not desc.split():
        raise ValueError("Empty FASTA identifier")
    return desc.split(None, 1)[0], desc


def _scan(f):
    """Yield (id, length, seq offset, line bases, width, header, end, uniform)."""
    line = f.readline()
    while line:
        key, _ = _header(line)
        seq = f.tell()
        start = seq - len(line)
        length = bases = width = 0
        uniform = True
        prev = None
        while True:
            end = f.tell()
            line = f.readline()
            if not line or line.startswith(b">"):
                break
            raw = line.rstrip(b"\r\n")
            n = len(b"".join(raw.split()))
            if prev is None:
                bases, width = n, len(line)
            elif prev != (bases, width):
                uniform = False
            uniform &= n > 0 and n <= bases and n == len(raw)
            prev = n, len(line)
            length += n
        yield key, length, seq, bases, width, start, end, uniform


def _indexed(f, fai, size):
    start = 0
    for row in fai:
        key, n, seq, bases, width = row.rstrip("\r\n").split("\t")
        n, seq, bases, width = map(int, (n, seq, bases, width))
        f.seek(start)
        actual, _ = _header(f.readline())
        if (
            actual != key
            or seq != f.tell()
            or n < 0
            or (n and not 0 < bases <= n)
            or not 0 <= width - bases <= 2
        ):
            raise ValueError("Invalid FASTA index entry: " + key)
        end = seq
        if n:
            lines, tail = divmod(n - 1, bases)
            end += lines * width + tail + 1
            f.seek(end)
            term = f.read(2)
            if term.startswith(b"\r\n"):
                end += 2
            elif term.startswith(b"\n"):
                end += 1
            elif end != size:
                raise ValueError("Invalid FASTA index record end: " + key)
        yield key, n, seq, bases, width, start, end, True
        start = end
    if start != size:
        raise ValueError("Incomplete FASTA index")


def _entries(f, path, fai, directory):
    stamp = identity(os.fstat(f.fileno()))
    size = stamp[2]
    if fai.is_file():
        with fai.open() as index:
            yield from _indexed(f, index, size)
        return
    # Publish only valid standard FAI files; irregular records retain exact spans.
    dest = Path(directory) / (path.name + ".fai")
    with tempfile.NamedTemporaryFile(mode="w", dir=directory, delete=False) as out:
        try:
            uniform = True
            for entry in _scan(f):
                uniform &= entry[-1]
                print(*entry[:5], sep="\t", file=out)
                yield entry
            out.close()
            if identity(os.stat(path)) != stamp:
                raise ValueError("Changed FASTA during index construction")
            if uniform:
                os.replace(out.name, dest)
        finally:
            Path(out.name).unlink(missing_ok=True)


def iter_fasta_range(fasta_path, start_offset, end_offset):
    with open(fasta_path, "rb") as f:
        initial = identity(os.fstat(f.fileno()))
        if not 0 <= start_offset <= end_offset <= initial[2]:
            raise ValueError("Range outside FASTA")
        for offset in {start_offset, end_offset} - {initial[2]}:
            f.seek(max(0, offset - 1))
            if f.read(2 if offset else 1) != (b"\n>" if offset else b">"):
                raise ValueError("Range not at record boundary")
        f.seek(start_offset)
        while f.tell() < end_offset:
            key, desc = _header(f.readline())
            chunks = []
            while f.tell() < end_offset and f.peek(1)[:1] != b">":
                line = f.readline()
                if not line:
                    raise ValueError("Truncated FASTA")
                chunks.append(b"".join(line.split()))
            yield key, desc, b"".join(chunks).decode("ascii")
        if identity(os.stat(fasta_path)) != initial:
            raise ValueError("FASTA changed during range scan")


class FaiReadStore(Mapping):
    def __init__(self, fasta_path, *, fai_path=None, directory=None, cache_bytes=8 << 20):
        self.path = Path(fasta_path).absolute()
        self._file = self.path.open("rb")
        self._identity = identity(os.fstat(self._file.fileno()))
        self._lock = RLock()
        self._rows = {}
        self._cache = OrderedDict()
        self._used = 0
        self._cap = min(cache_bytes, 64 << 20)
        try:
            for key, n, seq, _, _, start, end, _ in _entries(
                self._file, self.path, Path(fai_path or (str(self.path) + ".fai")), directory or Path.cwd()
            ):
                if key in self._rows:
                    raise ValueError("Duplicate FASTA identifier: " + key)
                self._rows[key] = (start, seq, end, n)
            self._check()
        except BaseException:
            self.close()
            raise

    def _check(self):
        if self._file.closed or identity(os.stat(self.path)) != self._identity:
            raise ValueError("Closed store or changed FASTA: " + str(self.path))

    def record_length(self, key):
        return self._rows[key][3]

    def __len__(self):
        self._check()
        return len(self._rows)

    def __iter__(self):
        self._check()
        return iter(self._rows)

    def __contains__(self, key):
        self._check()
        return key in self._rows

    def __getitem__(self, key):
        with self._lock:
            self._check()
            start, seq, end, length = self._rows[key]
            if key in self._cache:
                desc, bases = self._cache[key]
                self._cache.move_to_end(key)
            else:
                raw = os.pread(self._file.fileno(), end - start, start)
                actual, desc = _header(raw[: seq - start])
                bases = b"".join(raw[seq - start :].split())
                if actual != key or len(raw) != end - start or len(bases) != length or b">" in bases:
                    raise ValueError("Corrupt FASTA record: " + key)
                self._check()
                cost = len(bases) + len(desc) * 4 + 256
                if cost <= self._cap:
                    while self._used + cost > self._cap:
                        _, (d, b) = self._cache.popitem(last=False)
                        self._used -= len(b) + len(d) * 4 + 256
                    self._cache[key] = desc, bases
                    self._used += cost
            return SeqRecord(Seq(bases), id=key, name=key, description=desc)

    def close(self):
        with self._lock:
            self._file.close()
            self._cache.clear()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()


def plan_fai_ranges(fasta_path, *, fai_path=None, num_ranges=None, records_per_range=None, directory=None):
    if records_per_range is not None and records_per_range < 1 or num_ranges is not None and num_ranges < 1:
        raise ValueError("Expected positive range size/count")
    with FaiReadStore(fasta_path, fai_path=fai_path, directory=directory) as store:
        count = len(store)
        step = records_per_range or max(1, (count + (num_ranges or 1) - 1) // (num_ranges or 1))
        result = []
        for i, (lo, _, hi, _) in enumerate(store._rows.values()):
            if i % step == 0:
                start = lo
            if (i + 1) % step == 0 or i + 1 == count:
                result.append((len(result), start, hi, i % step + 1))
        return result


def open_store(path, directory, kind, *, legacy_path=None):
    idx = Path(directory) / (kind + "_reads.idx")
    if not idx.exists() and legacy_path and Path(legacy_path).is_file():
        idx = Path(legacy_path)
    if idx.is_file() or os.environ.get("DEGAP_LEGACY_INDEX_DB") == "1":
        return SeqIO.index_db(str(idx), [str(path)], "fasta")
    prepared = Path(directory).absolute() / "processed_reads"
    index_dir = (
        prepared if Path(path).absolute().parent == prepared and not prepared.is_symlink() else directory
    )
    return FaiReadStore(path, directory=index_dir)


def working_fasta(root, platform):
    """DEGAP's prepared path, or the explicitly produced residual pool."""
    root = Path(root)
    parent = root / "processed_reads" / (platform + "_reads.fa")
    directory = root / "read-subtraction" / platform
    if directory.exists():
        import json
        from ReadSubtraction import verify

        receipt = json.loads((directory / "read-subtraction.json").read_text())
        return Path(verify(receipt, platform=platform, parent=parent))
    return parent
