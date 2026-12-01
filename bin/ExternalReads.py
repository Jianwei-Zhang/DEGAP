"""Validate immutable inputs before exposing them through the normal job layout."""
import gzip
import hashlib
from pathlib import Path

from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqIO.QualityIO import FastqGeneralIterator


def add_options(parser):
    for kind in ('hifi', 'ont'):
        parser.add_argument(f'--prepared-{kind}-fasta', help=f'Read-only normalized {kind} FASTA; provide raw FASTQ as well when original qualities are needed')
        parser.add_argument(f'--prepared-{kind}-parts', help='Read-only directory of ordered .fa/.fasta chunks (100000 records except the last); requires matching prepared FASTA')


def options(args):
    return {f'prepared_{k}_{item}': getattr(args, f'prepared_{k}_{item}', None)
            for k in ('hifi', 'ont') for item in ('fasta', 'parts')}


def _digest(paths, *, chunks=False, raw=False):
    digest = hashlib.sha256()
    for i, path in enumerate(paths):
        opener = gzip.open if raw and str(path).lower().endswith('.gz') else open
        with opener(path, 'rt') as stream:
            first = stream.read(1)
            stream.seek(0)
            if raw and first == '@':
                records = FastqGeneralIterator(stream)
            elif first == '>':
                records = SimpleFastaParser(stream)
            else:
                raise ValueError(f'Expected nonempty sequence input: {path}')
            count = 0
            for record in records:
                title, seq = record[:2]
                if not title.strip() or not seq:
                    raise ValueError(f'Empty sequence or header: {path}')
                digest.update(title.encode() + b'\0' + seq.encode() + b'\0')
                count += 1
            if not count or chunks and (count > 100000 or i < len(paths)-1 and count != 100000):
                raise ValueError(f'Unexpected record count {count} in {path}')
    return digest.hexdigest()


def validate(kind, raw, fasta, parts, output):
    if not fasta:
        if parts:
            raise ValueError(f'--prepared-{kind}-parts requires --prepared-{kind}-fasta')
        return None
    fasta = Path(fasta).resolve(strict=True)
    if fasta.suffix.lower() not in ('.fa', '.fasta', '.fna') or fasta.is_relative_to(output.resolve()):
        raise ValueError(f'Expected external plain FASTA outside output: {fasta}')
    digest = _digest([fasta])
    if raw and _digest(raw if isinstance(raw, (list, tuple)) else [raw], raw=True) != digest:
        raise ValueError(f'Original {kind} records do not match prepared FASTA')
    info = {'path': str(fasta), 'records_sha256': digest}
    if parts:
        directory = Path(parts).resolve(strict=True)
        files = sorted(directory.glob('*.fa*'))
        if (directory.is_relative_to(output.resolve()) or not files or
                any(not p.is_file() or p.suffix not in ('.fa', '.fasta') or
                    p.resolve().is_relative_to(output.resolve()) for p in files) or
                _digest(files, chunks=True) != digest):
            raise ValueError(f'Invalid or mismatched {kind} FASTA parts: {directory}')
        info['parts'] = str(directory)
    return info


def bind(link, source):
    if link.is_symlink() and link.resolve() == Path(source):
        return
    link.symlink_to(source)
