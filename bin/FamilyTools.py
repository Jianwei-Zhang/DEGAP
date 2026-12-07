"""Checked legacy-tool execution for the extension-family adapters only."""
import os
import gzip
import hashlib
import json
import re
import time
import tempfile
from contextlib import ExitStack
from pathlib import Path
import shlex
import subprocess
import sys


_FADVISE_MIN_BYTES = 16 * 1024 * 1024
_FADVISE_WINDOW_BYTES = 64 * 1024 * 1024
_STREAM_CHUNK_BYTES = 4 * 1024 * 1024


def drop_file_cache(path, *, min_bytes=_FADVISE_MIN_BYTES):
    """Hint the OS to evict clean page-cache pages for large sequential scans."""
    fadvise = getattr(os, "posix_fadvise", None)
    dontneed = getattr(os, "POSIX_FADV_DONTNEED", None)
    if fadvise is None or dontneed is None or not path:
        return
    try:
        st = os.stat(path)
        if st.st_size < min_bytes:
            return
        fd = os.open(path, os.O_RDONLY)
        try:
            fadvise(fd, 0, 0, dontneed)
        finally:
            os.close(fd)
    except OSError:
        pass


def _stream_file_nocache(path, *, chunk_bytes=_STREAM_CHUNK_BYTES, evict_bytes=_FADVISE_WINDOW_BYTES):
    """Stream a file to stdout while rolling-evicting clean read cache."""
    if str(path).endswith('.gz'):
        if os.path.getsize(path) == 0:
            raise EOFError('Empty file is not a gzip stream')
        with gzip.open(path, 'rb') as source:
            for block in iter(lambda: source.read(chunk_bytes), b''):
                sys.stdout.buffer.write(block)
        return 0
    try:
        fd = os.open(path, os.O_RDONLY)
    except OSError as exc:
        sys.stderr.write(f"stream-part: {path}: {exc}\n")
        return 2
    out_fd = sys.stdout.fileno()
    fadvise = getattr(os, "posix_fadvise", None)
    dontneed = getattr(os, "POSIX_FADV_DONTNEED", None)
    sequential = getattr(os, "POSIX_FADV_SEQUENTIAL", None)
    try:
        file_size = os.fstat(fd).st_size
        use_fadvise = fadvise is not None and dontneed is not None and file_size >= _FADVISE_MIN_BYTES
        if use_fadvise and sequential is not None:
            try:
                fadvise(fd, 0, 0, sequential)
            except OSError:
                pass
        offset = 0
        evicted_to = 0
        while True:
            data = os.read(fd, chunk_bytes)
            if not data:
                break
            view = memoryview(data)
            written = 0
            while written < len(view):
                written += os.write(out_fd, view[written:])
            offset += len(data)
            if use_fadvise and offset - evicted_to >= evict_bytes:
                try:
                    fadvise(fd, evicted_to, offset - evicted_to, dontneed)
                except OSError:
                    pass
                evicted_to = offset
        if use_fadvise and offset > evicted_to:
            try:
                fadvise(fd, evicted_to, offset - evicted_to, dontneed)
            except OSError:
                pass
    except BrokenPipeError:
        return 0
    finally:
        os.close(fd)
    return 0


def _stream_part_command():
    py = shlex.quote(sys.executable)
    helper = shlex.quote(str(Path(__file__).resolve()))
    return f'{py} {helper} stream-part "$PART_FILE"'


def run_parallel(stage, script, manifest, threads, *, private=None):
    from ResourceLeaseClient import BrokerClient, request, round_threads
    client = BrokerClient.from_env()
    threads = round_threads(threads)
    def argv(cpu):
        print(f"[grant] {stage}: parallel -j {cpu} manifest={manifest}", flush=True)
        return ['parallel', '--will-cite', '-j', str(cpu), 'bash', str(script),
                *([str(private)] if private else []), '::::', str(manifest)]
    if client is None:
        subprocess.run(argv(threads), check=True)
    else:
        with open(manifest) as paths:
            readers = min(threads, sum(1 for _ in paths))
        # One streaming Python/rg/awk pipeline per admitted shard, not one
        # genome-sized allocation. No scheduler or memory-per-core assumption.
        peak = (64 + 128 * readers) << 20
        code, _ = client.run_supervised(argv, req_dict=request(stage, manifest, threads, peak))
        if code:
            raise subprocess.CalledProcessError(code, stage)


def shell_command(command, strict=False):
    # Bind mapper threads at launch, not in the sealed logical BAM command.
    match = re.match(r"^minimap2 -t (\d+)\b", command)
    if match:
        from ResourceLeaseClient import BrokerClient, request, round_threads
        threads = round_threads(int(match[1]))
        client = BrokerClient.from_env()
        def bound(cpu):
            print(f"[grant] minimap2 -t {cpu}", flush=True)
            return command[:match.start(1)] + str(cpu) + command[match.end(1):]
        if client:
            reference = shlex.split(command.split(' | ', 1)[0])[-2]
            peak = (2 << 30) + 8 * os.stat(reference).st_size
            code, _ = client.run_supervised(lambda cpu: ['bash', '-o', 'pipefail', '-c', bound(cpu)],
                req_dict=request('minimap2', command.split('>')[-1].strip(), threads, peak))
            if code and strict:
                raise subprocess.CalledProcessError(code, command)
            return code
        command = bound(threads)
    if strict:
        # A successful samtools/redirect must not hide failed minimap2 upstream.
        return subprocess.run(["bash", "-o", "pipefail", "-c", command], check=True).returncode
    return os.system(command)


def rg_extract_script(destination, top1_destination=None, *, strict=True):
    """Stream-filter FASTA records via rg (--no-mmap -j 1) in O(1) RAM.

    rg status 1 means no matches, status >=2 is a real failure.
    When top1_destination is provided, the single longest matching record is
    extracted in the same awk pass without seqkit sort or intermediate copies.
    """
    stream_cmd = _stream_part_command()
    rg_pipe = (
        f'{stream_cmd} | '
        '(rc=0; rg --no-mmap -j 1 -f "$KMER_FILE" -F -B 1 -N -I - || rc=$?; '
        '[ "$rc" -eq 0 ] || [ "$rc" -eq 1 ] || exit "$rc")'
    )
    if top1_destination:
        awk_cmd = (
            f'awk -v top1="{top1_destination}" \''
            '$0 == "--" { next } '
            '{ print } '
            '/^>/ { if (hdr != "" && curlen > bestlen) { bestlen = curlen; besthdr = hdr; bestseq = seq } '
            'hdr = $0; seq = ""; curlen = 0; next } '
            '{ line = $0; sub(/[ \\t\\r]+$/, "", line); seq = seq line; curlen += length(line) } '
            'END { if (hdr != "" && curlen > bestlen) { bestlen = curlen; besthdr = hdr; bestseq = seq } '
            'if (besthdr != "") { print besthdr > top1; print bestseq > top1; close(top1) } }\''
        )
        prefix = f'rm -f "{top1_destination}"\n'
    else:
        awk_cmd = "awk '$0 != \"--\"'"
        prefix = ""
    if strict:
        return f'set -o pipefail\n{prefix}{rg_pipe} | {awk_cmd} > "{destination}"\n'
    return f'{prefix}({rg_pipe} | {awk_cmd} > "{destination}") 2>/dev/null || touch "{destination}"\n'


def rg_count_script(destination, *, strict=True):
    """Stream-count k-mer matches via rg (--no-mmap -j 1) + awk without sort."""
    stream_cmd = _stream_part_command()
    rg_pipe = (
        f'{stream_cmd} | '
        '(rc=0; rg --no-mmap -j 1 -o -F -I -f "$QUERY_FILE" - || rc=$?; '
        '[ "$rc" -eq 0 ] || [ "$rc" -eq 1 ] || exit "$rc")'
    )
    awk_cmd = "awk '{c[$0]++} END {for (k in c) print k, c[k]}'"
    if strict:
        return f'set -o pipefail\n{rg_pipe} | {awk_cmd} > "{destination}"\n'
    return f'({rg_pipe} | {awk_cmd} > "{destination}") 2>/dev/null || touch "{destination}"\n'


# Repeated families share large read inputs. Hash unchanged content once per
# process, fenced by inode/size/mtime/ctime and bounded to avoid retaining paths.
def content_hash(path):
    from pathlib import Path
    path = Path(path).resolve()
    before = path.stat()
    stamp = (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns, before.st_ctime_ns)
    import time
    # Coarse filesystem timestamps can stay identical during a same-size rewrite.
    # Do not memoize small/recent files; immutable large read inputs still share
    # their content hash once their timestamp has settled.
    if before.st_size <= 1024 * 1024 or max(before.st_mtime, before.st_ctime) >= time.time() - 2.0:
        digest = _read_hash(str(path))
    else:
        digest = _hash_at_stamp(str(path), stamp)
    after = path.stat()
    if stamp != (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns):
        raise ValueError(f"Input changed while hashing: {path}")
    return digest


from functools import lru_cache


@lru_cache(maxsize=256)
def _hash_at_stamp(path, stamp):
    return _read_hash(path)


def _read_hash(path):
    import hashlib
    digest = hashlib.sha256()
    fadvise = getattr(os, "posix_fadvise", None)
    dontneed = getattr(os, "POSIX_FADV_DONTNEED", None)
    sequential = getattr(os, "POSIX_FADV_SEQUENTIAL", None)
    with open(path, "rb") as stream:
        fd = stream.fileno()
        try:
            file_size = os.fstat(fd).st_size
        except OSError:
            file_size = 0
        use_fadvise = fadvise is not None and dontneed is not None and file_size >= _FADVISE_MIN_BYTES
        if use_fadvise and sequential is not None:
            try:
                fadvise(fd, 0, 0, sequential)
            except OSError:
                pass
        offset = 0
        evicted_to = 0
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
            offset += len(block)
            if use_fadvise and offset - evicted_to >= _FADVISE_WINDOW_BYTES:
                try:
                    fadvise(fd, evicted_to, offset - evicted_to, dontneed)
                except OSError:
                    pass
                evicted_to = offset
        if use_fadvise and offset > evicted_to:
            try:
                fadvise(fd, evicted_to, offset - evicted_to, dontneed)
            except OSError:
                pass
    return digest.hexdigest()


def mapped_bam(command, bam_path, inputs):
    """A completed minimap2/samtools pipeline survives later reads-filter faults."""
    import shutil
    from pathlib import Path
    import pysam
    from ExtensionFamilies import atomic_json, fingerprint, read_json
    bam = Path(bam_path)
    bam.parent.mkdir(parents=True, exist_ok=True)
    receipt_path = Path(str(bam) + ".receipt.json")
    tools = {}
    for name in ("minimap2", "samtools"):
        path = shutil.which(name)
        if not path:
            raise FileNotFoundError(f"Required mapping tool is unavailable: {name}")
        tools[name] = (path, content_hash(path))
    identity = fingerprint({"mapping": 1, "command": command, "tools": tools,
                            "inputs": [(str(p), content_hash(p)) for p in inputs]})
    if receipt_path.exists():
        receipt = read_json(receipt_path)
        if (receipt.get("identity") != identity or not bam.is_file() or
                receipt.get("sha256") != content_hash(bam)):
            raise ValueError(f"Completed mapping changed: {bam}")
        return 0
    shell_command(command, strict=True)
    with pysam.AlignmentFile(str(bam), "rb") as alignment:
        alignment.check_truncation()
    atomic_json(receipt_path, {"identity": identity, "sha256": content_hash(bam)})
    return 0


class RoughScanError(IOError):
    """An unreadable source is not a valid no-hit result, even in legacy mode."""


def _manifest(parts):
    rows = []
    for name in parts:
        path = Path(name).resolve(strict=True)
        st = path.stat()
        rows.append((Path(name).name, str(path), st.st_dev, st.st_ino, st.st_size,
                     st.st_mtime_ns, st.st_ctime_ns))
    return rows


class _RoughRouter:
    """Aho-Corasick over literal, case-sensitive DNA bytes; output bits are requests.

    Failure transitions include suffix outputs (including overlapping words).
    No Python regex alternation / per-request search on chromosome-sized pools.
    """
    alphabet = b'ACGTNacgtn'
    width = len(alphabet) + 1  # every other byte resets to root
    symbols = bytes.maketrans(alphabet, bytes(range(len(alphabet))))

    def __init__(self, words):
        from array import array
        from collections import deque
        width = self.width
        empty = array('I', [0]) * width
        edges = array('I', empty)
        hits = [0]
        for owner, patterns in enumerate(words):
            for pattern in patterns:
                state = 0
                for symbol in pattern.translate(self.symbols):
                    edge = state * width + symbol
                    if not edges[edge]:
                        edges[edge] = len(hits)
                        edges.extend(empty)
                        hits.append(0)
                    state = edges[edge]
                hits[state] |= 1 << owner
        fail = array('I', [0]) * len(hits)
        queue = deque(state for state in edges[:width] if state)
        while queue:
            state = queue.popleft()
            for symbol in range(width - 1):
                edge = state * width + symbol
                child = edges[edge]
                back = edges[fail[state] * width + symbol]
                if child:
                    fail[child] = back
                    hits[child] |= hits[back]
                    queue.append(child)
                else:
                    edges[edge] = back
        self.edges, self.hits = edges, hits
        self.encode = bytes(self.alphabet.index(c) if c in self.alphabet else width-1 for c in range(256))
        self.all = (1 << len(words)) - 1

    def owners(self, text):
        state = result = 0
        edges, hits, width = self.edges, self.hits, self.width
        for symbol in text.translate(self.encode):
            state = edges[state * width + symbol]
            result |= hits[state]
            if result == self.all:
                break
        return result


def _rough_wave(manifest, requests):
    """Only route canonical records. rg still decides rough hits and longest ties."""
    words = []
    for req in requests:
        data = Path(req['patterns']).read_bytes()
        if hashlib.sha256(data).hexdigest() != req['pattern_sha256']:
            raise RoughScanError('Rough patterns changed before dispatch')
        words.append(data.splitlines())
    if any(not pats or any(not re.fullmatch(b'[ACGTNacgtn]+', p) for p in pats) for pats in words):
        return False
    # Bound automaton scratch before allocation. Oversized waves use rg.
    if sum(map(len, {p for pats in words for p in pats})) > 1_000_000:
        return False
    router = _RoughRouter(words)
    for basename, path, *_ in manifest:
        with ExitStack() as stack:
            buffers = [stack.enter_context((Path(req['private']) / (basename+'.raw')).open('wb')) for req in requests]
            opener = gzip.open if basename.endswith('.gz') else open
            if opener is gzip.open and os.path.getsize(path) == 0:
                raise EOFError('Empty file is not a gzip stream')
            source = stack.enter_context(opener(path, 'rb'))
            # An unterminated/malformed line must not allocate a whole shard.
            # Oversized intact records take the original reader, never a prefix.
            for header in iter(lambda: source.readline(64 << 10), b''):
                seq = source.readline(4 << 20)
                # Header hits have line-context semantics, potentially reaching
                # back into a previous record. Do not approximate this case.
                if (not re.fullmatch(rb'>[!-~][ -~]*\n', header) or router.owners(header) or
                        not re.fullmatch(rb'[A-Za-z]+\n', seq)):
                    return False
                owners = router.owners(seq)
                while owners:
                    bit = owners & -owners
                    out = buffers[bit.bit_length()-1]
                    out.write(header)
                    out.write(seq)
                    owners ^= bit
        if not basename.endswith('.gz'):
            drop_file_cache(path)
    return True


def batched_rough_inputs(platform, parts, patterns, private, *, window=0.6):
    """Cross-exec rendezvous scoped to one parent pool and exact ordered manifest.

    A leader holds a per-wave flock until every private spool is closed. If it
    dies, waiters acquire that lock but see no completion, never partial hits.
    No family, broker or platform lock is held during the disk pass.
    """
    import fcntl
    root = os.environ.get('DEGAP_SCAN_RUNTIME')
    if not root or os.environ.get('RIPGREP_CONFIG_PATH') or os.environ.get('DEGAP_DISABLE_BATCH_SCAN'):
        return False
    manifest = _manifest(parts)
    if len({row[0] for row in manifest}) != len(manifest):
        return False
    key = hashlib.sha256(json.dumps([platform, manifest]).encode()).hexdigest()
    queue = Path(root) / key
    queue.mkdir(exist_ok=True)
    if Path(patterns).stat().st_size > 1 << 20:
        return False
    pattern_hash = hashlib.sha256(Path(patterns).read_bytes()).hexdigest()
    req = dict(patterns=os.path.abspath(patterns), private=os.path.abspath(private),
               pattern_sha256=pattern_hash)
    with ExitStack() as stack:
        with (queue/'lock').open('a') as mutex:
            fcntl.flock(mutex, fcntl.LOCK_EX)
            pointer = queue/'open'
            now = time.monotonic()
            wave = Path(pointer.read_text()) if pointer.exists() else None
            leader = wave is None or now >= float((wave/'deadline').read_text())
            if leader:
                wave = Path(tempfile.mkdtemp(dir=queue))
                deadline = now + window
                (wave/'deadline').write_text(str(deadline))
            gate = stack.enter_context((wave/'owner').open('a'))
            if leader:
                fcntl.flock(gate, fcntl.LOCK_EX)
                pointer.write_text(str(wave))
            with (wave/'requests').open('a') as out:
                out.write(json.dumps(req)+'\n')
        if leader:
            time.sleep(max(0, deadline-time.monotonic()))
            with (queue/'lock').open('a') as mutex:
                fcntl.flock(mutex, fcntl.LOCK_EX)
                if pointer.exists() and pointer.read_text() == str(wave):
                    pointer.unlink()
                requests = [json.loads(line) for line in (wave/'requests').read_text().splitlines()]
            success = False
            if len(requests) > 1:
                from ResourceLeaseClient import BrokerClient, request
                client = BrokerClient.from_env()
                if client is None:
                    success = _rough_wave(manifest, requests)
                else:
                    (wave/'manifest').write_text(json.dumps(manifest))
                    code, _ = client.run_supervised([sys.executable, __file__, 'route-wave', str(wave)],
                        req_dict=request('rg-route', wave.name, 1))
                    if code:
                        raise RoughScanError('Shared rough-scan process failed')
                    success = json.loads((wave/'routed').read_text())
            if _manifest(parts) != manifest:
                raise IOError('Prepared read manifest changed during rough scan')
            (wave/'result').write_text(json.dumps(success))
        else:
            fcntl.flock(gate, fcntl.LOCK_SH)
        if not (wave/'result').exists():
            raise IOError('Rough scan leader failed; private buffers are not complete')
        if not leader and _manifest(parts) != manifest:
            raise RoughScanError('Prepared read manifest changed while waiting')
        if hashlib.sha256(Path(patterns).read_bytes()).hexdigest() != pattern_hash:
            raise RoughScanError('Rough patterns changed while waiting')
        return json.loads((wave/'result').read_text())


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "stream-part":
        raise SystemExit(_stream_file_nocache(sys.argv[2]))
    if len(sys.argv) == 3 and sys.argv[1] == 'route-wave':
        wave = Path(sys.argv[2])
        requests = [json.loads(row) for row in (wave/'requests').read_text().splitlines()]
        routed = _rough_wave(json.loads((wave/'manifest').read_text()), requests)
        (wave/'routed').write_text(json.dumps(routed))
        raise SystemExit(0)
    raise SystemExit("Usage: FamilyTools.py (stream-part|route-wave) <path>")
