"""Read-only, record-addressed FASTA access. Offsets are always binary offsets."""

import math
import os
import re
import tempfile
from collections import OrderedDict
from collections.abc import Mapping
from pathlib import Path
from threading import RLock
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

_INVALID_SEQ_RE = re.compile(rb"[\s>]")


def identity(st):
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


def _strip_eol(line):
    """Strip a single LF or CRLF terminator and reject any bare CR."""
    if line.endswith(b"\r\n"):
        body = line[:-2]
    elif line.endswith(b"\n"):
        body = line[:-1]
    else:
        body = line
    if b"\r" in body:
        raise ValueError("Bare carriage return in FASTA")
    return body


def _header(line):
    body = _strip_eol(line)
    if not body.startswith(b">"):
        raise ValueError("Not a FASTA header boundary")
    desc = body[1:].rstrip().decode()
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
            raw = _strip_eol(line)
            n = len(b"".join(raw.split()))
            if prev is None:
                bases, width = n, len(line)
            elif prev != (bases, width):
                uniform = False
            if prev is not None and line.endswith((b"\r\n", b"\n")) and len(line) - n != width - bases:
                uniform = False
            uniform &= n > 0 and n <= bases and n == len(raw)
            prev = n, len(line)
            length += n
        yield key, length, seq, bases, width, start, end, uniform


def _validate_fai_record_body(f, key, n, seq, bases, width, size):
    eol_len = width - bases
    if not 0 <= eol_len <= 2:
        raise ValueError("Invalid FASTA index line geometry: " + key)
    if n == 0:
        if bases != 0 or width != 0:
            raise ValueError("Invalid FASTA index empty record: " + key)
        return seq
    if not 0 < bases <= n:
        raise ValueError("Invalid FASTA index line bases: " + key)
    lines, tail = divmod(n - 1, bases)
    if lines > 0 and eol_len == 0:
        raise ValueError("Invalid FASTA index line width: " + key)
    eol = b"\n" if eol_len == 1 else b"\r\n" if eol_len == 2 else b""
    chunk_lines = max(1, (1 << 20) // width) if width else 1
    rem = lines
    while rem > 0:
        take = min(rem, chunk_lines)
        block = f.read(take * width)
        if len(block) != take * width:
            raise ValueError("Truncated FASTA record: " + key)
        for offset in range(0, len(block), width):
            if block[offset + bases : offset + width] != eol:
                raise ValueError("Invalid FASTA index line geometry: " + key)
            if _INVALID_SEQ_RE.search(block[offset : offset + bases]):
                raise ValueError("Invalid FASTA index sequence content: " + key)
        rem -= take
    tail_bases = tail + 1
    rem_tail = tail_bases
    while rem_tail > 0:
        seg = f.read(min(rem_tail, 1 << 20))
        if not seg:
            raise ValueError("Truncated FASTA record: " + key)
        if _INVALID_SEQ_RE.search(seg):
            raise ValueError("Invalid FASTA index sequence content: " + key)
        rem_tail -= len(seg)
    end = seq + lines * width + tail_bases
    term = f.read(2)
    if term.startswith(b"\r\n"):
        if eol_len != 2:
            raise ValueError("Invalid FASTA index line ending: " + key)
        end += 2
    elif term.startswith(b"\n"):
        if eol_len != 1:
            raise ValueError("Invalid FASTA index line ending: " + key)
        end += 1
    elif end != size:
        raise ValueError("Invalid FASTA index record end: " + key)
    return end


def _indexed(f, fai, size):
    start = 0
    for row in fai:
        parts = row.rstrip("\r\n").split("\t")
        if len(parts) != 5:
            raise ValueError("Malformed FASTA index row")
        key, n, seq, bases, width = parts
        n, seq, bases, width = map(int, (n, seq, bases, width))
        f.seek(start)
        actual, _ = _header(f.readline())
        if actual != key or seq != f.tell() or n < 0:
            raise ValueError("Invalid FASTA index entry: " + key)
        end = _validate_fai_record_body(f, key, n, seq, bases, width, size)
        yield key, n, seq, bases, width, start, end, True
        start = end
    if start != size:
        raise ValueError("Incomplete FASTA index")


def _entries(f, path, fai, directory):
    link_stamp = identity(os.lstat(path))
    stamp = identity(os.fstat(f.fileno()))
    if identity(os.stat(path)) != stamp:
        raise ValueError("Changed FASTA before index construction")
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
            if (
                identity(os.lstat(path)) != link_stamp
                or identity(os.stat(path)) != stamp
                or identity(os.fstat(f.fileno())) != stamp
            ):
                raise ValueError("Changed FASTA during index construction")
            if uniform:
                os.replace(out.name, dest)
        finally:
            Path(out.name).unlink(missing_ok=True)


def iter_fasta_range(fasta_path, start_offset, end_offset):
    link_initial = identity(os.lstat(fasta_path))
    with open(fasta_path, "rb") as f:
        initial = identity(os.fstat(f.fileno()))
        if identity(os.lstat(fasta_path)) != link_initial or identity(os.stat(fasta_path)) != initial:
            raise ValueError("FASTA changed during range scan")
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
                raw = _strip_eol(line)
                chunks.append(b"".join(raw.split()))
            yield key, desc, b"".join(chunks).decode("ascii")
        if (
            identity(os.lstat(fasta_path)) != link_initial
            or identity(os.stat(fasta_path)) != initial
            or identity(os.fstat(f.fileno())) != initial
        ):
            raise ValueError("FASTA changed during range scan")


class FaiReadStore(Mapping):
    def __init__(self, fasta_path, *, fai_path=None, directory=None, cache_bytes=8 << 20):
        self.path = Path(fasta_path).absolute()
        self._link_identity = identity(os.lstat(self.path))
        self._file = self.path.open("rb")
        self._identity = identity(os.fstat(self._file.fileno()))
        self._lock = RLock()
        self._rows = {}
        self._cache = OrderedDict()
        self._used = 0
        self._cap = min(cache_bytes, 64 << 20)
        try:
            self._check()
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
        if self._file.closed:
            raise ValueError("Closed store or changed FASTA: " + str(self.path))
        try:
            link_now = identity(os.lstat(self.path))
            path_now = identity(os.stat(self.path))
            fd_now = identity(os.fstat(self._file.fileno()))
        except OSError as exc:
            raise ValueError("Closed store or changed FASTA: " + str(self.path)) from exc
        if link_now != self._link_identity or path_now != self._identity or fd_now != self._identity:
            raise ValueError("Closed store or changed FASTA: " + str(self.path))

    def record_length(self, key):
        self._check()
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
                seq_raw = raw[seq - start :]
                if b"\r" in seq_raw.replace(b"\r\n", b""):
                    raise ValueError("Bare carriage return in FASTA: " + key)
                bases = b"".join(seq_raw.split())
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


def seed_length_for_max(max_len):
    if max_len <= 0:
        return 1
    a = 10 ** int(math.log(max_len, 10))
    return int(a * (max_len / a + 1))


def fasta_stats(fasta_path, *, directory=None):
    """Exact O(N_reads) parent-library summary verified through FaiReadStore."""
    if directory is not None:
        with FaiReadStore(fasta_path, directory=directory) as store:
            lengths = [row[3] for row in store._rows.values()]
    else:
        with tempfile.TemporaryDirectory() as tmp:
            with FaiReadStore(fasta_path, directory=tmp) as store:
                lengths = [row[3] for row in store._rows.values()]
    count = len(lengths)
    total = sum(lengths)
    min_len = min(lengths) if lengths else 0
    max_len = max(lengths) if lengths else 0
    mean_len = (total / count) if count else 0.0
    return {
        "Number": count,
        "TolalLenth": total,
        "MinLength": min_len,
        "MeanLength": mean_len,
        "MaxLength": max_len,
        "SeedLength": seed_length_for_max(max_len),
    }


def read_stats_file(stats_file):
    stats = {}
    with open(stats_file, "r") as handle:
        for line in handle:
            parts = line.strip().split("\t")
            if len(parts) != 2:
                continue
            key, value = parts
            try:
                stats[key] = float(value) if "." in value else int(value)
            except ValueError:
                stats[key] = value
    return stats


def stats_match_parent(stats, expected):
    if not isinstance(stats, dict) or not stats:
        return False
    try:
        num = int(stats["Number"])
        tot = int(stats.get("TolalLenth", stats.get("TotalLength")))
        max_len = int(stats["MaxLength"])
        seed_len = int(float(stats["SeedLength"]))
    except (KeyError, TypeError, ValueError):
        return False
    return (
        num == expected["Number"]
        and tot == expected["TolalLenth"]
        and max_len == expected["MaxLength"]
        and seed_len == expected["SeedLength"]
    )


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
