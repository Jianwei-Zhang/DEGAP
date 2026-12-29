"""Tiny per-round parity fixtures. No assembly or production data required."""
import errno
import gzip
import io
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace as NS
from unittest.mock import patch

import pysam
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import FamilyTools as tools
import FindExtensionReads as reads
import GapFillerClass as gap
from FindExtensionContigs import FindExtensionContigs
from ReadStore import FaiReadStore, ReadStoreIntegrityError


class Fixture(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        env = patch.dict(os.environ, {k: v for k, v in os.environ.items()
                                      if not k.startswith(('DEGAP_', 'RIPGREP_', 'CGAT_BROKER', 'CGAT_RESOURCE_BROKER', 'CGAT_STRICT_VERIFY'))}, clear=True)
        env.start()
        self.addCleanup(env.stop)
        self.f = object.__new__(reads.FindExtensionReads)
        self.f.strict_tools = True
        self.f.usedReads = []
        self.f.out = str(self.root)
        self.base = NS(thread=4, flag='left', data_type='mixed', _rough_misses={}, tag='L', edge=100)
        self.f.roundInput = NS(elongation=NS(roundDir=str(self.root), base=self.base),
                              inputSeedSequence=SeqRecord(Seq('A' * 4000), id='seed'))

    def file(self, name, data):
        path = self.root / name
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(data)
        return path


class StreamTests(Fixture):
    @unittest.skipUnless(hasattr(os, 'sendfile') and hasattr(os, 'posix_fadvise'), 'Linux streaming')
    def test_short_send_then_fallback_and_range_eviction(self):
        data = bytes(range(90))
        src = self.file('part.fa', data)
        with tempfile.TemporaryFile() as out:
            def transfer(dst, fd, offset, size):
                self.assertIsNone(offset)
                if os.lseek(fd, 0, os.SEEK_CUR) == 7:
                    return os.write(dst, os.read(fd, 3))
                raise OSError(errno.EINVAL, 'unsupported pipe')
            with patch.object(tools, '_FADVISE_MIN_BYTES', 1), patch.object(sys, 'stdout', out), \
                    patch.object(os, 'sendfile', side_effect=transfer) as send, patch.object(os, 'posix_fadvise') as advise:
                tools._stream_file_nocache(src, start=7, end=29, chunk_bytes=5, evict_bytes=8)
            out.seek(0)
            self.assertEqual(out.read(), data[7:29])
            self.assertEqual(send.call_count, 2)
            self.assertEqual([c.args[1:3] for c in advise.call_args_list if c.args[-1] == os.POSIX_FADV_DONTNEED],
                             [(7, 8), (15, 10), (25, 4)])
            with self.assertRaises(ValueError), patch.object(sys, 'stdout', out):
                tools._stream_file_nocache(src, start=10, end=100)
            with self.assertRaises(ValueError), patch.object(sys, 'stdout', out):
                tools._stream_file_nocache(src, start=100)
            gz = self.file('part.fa.gz', gzip.compress(data))
            with self.assertRaises(ValueError), patch.object(sys, 'stdout', out):
                tools._stream_file_nocache(gz, start=1, end=10)


@unittest.skipUnless(shutil.which('rg') and shutil.which('parallel'), 'rg and GNU parallel required')
class ScanTests(Fixture):
    def setUp(self):
        super().setUp()
        self.words = self.file('query', b'ACGT\n')
        self.shard = self.file('z |a.fa', b'>first\nACGTAAAAAAAA\n>tie\nACGTAAAAAAAA\n>nomatch\nTTTT\n'
                               b'>multi\nACGT\nACGT\n>gap\nCCCC\n>header-ACGT\nGG\n>end\nACGT')

    def rough(self, parts, threads=4):
        groups = self.f._rough_scans({'hifi': parts}, 'left', str(self.root), self.words, threads)
        folder = self.root / 'temp_hifi_stage1'
        return [(Path(p).name, Path(p).read_bytes()) for p in groups.get('hifi', [])], {
            p.name: p.read_bytes() for p in folder.glob('*.top1.fa') if p.stat().st_size}

    @patch.object(tools, '_SLICE_BYTES', 12)
    def test_slices_manifest_multiline_header_tie_gzip_and_eof(self):
        data = self.shard.read_bytes()
        gz = self.file('a.fa.gz', gzip.compress(data))
        no = self.file('none.fna', b'>no\nTTTT\n' * 5)
        for name in ('a.fa.gz', 'x.raw', 'x.fastq'):
            self.assertFalse(tools.rough_ranges(self.root / name, self.words, 4))
        spans = tools.rough_ranges(self.shard, self.words, 4)
        self.assertGreater(len(spans), 2)
        self.assertEqual(b''.join(data[a:b] for a, b in spans), data)
        for a, b in spans[1:]:
            self.assertEqual(data[a - 1:a + 1], b'\n>')
            self.assertFalse(data[a:].startswith(b'>header-ACGT'))
        parts = [self.shard, gz, no]
        expected = self.rough(parts, 1)
        self.assertEqual(self.rough(parts), expected)
        self.assertEqual(expected[0][0][1], expected[0][1][1])
        self.assertEqual(expected[1]['z |a.fa.top1.fa'], b'>first\nACGTAAAAAAAA\n')
        self.assertEqual(self.rough([no])[0], [])
        self.assertIn(('hifi', 'left'), self.base._rough_misses)

    @patch.object(tools, '_SLICE_BYTES', 12)
    def test_mixed_slices_same_basename_and_changed_source(self):
        other = self.file('ont/' + self.shard.name, self.shard.read_bytes().replace(b'AAAA', b'GGGG'))
        groups = {'hifi': [self.shard], 'ont': [other]}
        def run(n):
            paths = self.f._rough_scans(groups, 'left', str(self.root), self.words, n)
            return {k: Path(v[0]).read_bytes() for k, v in paths.items()}
        expected = run(1)
        self.assertNotEqual(expected['hifi'], expected['ont'])
        self.assertEqual(run(4), expected)
        def mutate(*args, **kwargs):
            tools.run_parallel(*args, **kwargs)
            other.write_bytes(other.read_bytes() + b'>added\nACGT\n')
        with patch.object(reads, 'run_parallel', side_effect=mutate), self.assertRaises(tools.RoughScanError):
            run(4)

    def test_spools_and_detached_replay_never_sliced(self):
        expected = self.rough([self.shard], 1)
        def spool(platform, parts, patterns, private, **kwargs):
            shutil.copyfile(self.shard, Path(private) / (self.shard.name + '.raw'))
            return True
        replay = tools.DetachedRoughReplay(tuple(tools._manifest([self.shard])), self.words, self.words.read_bytes())
        with patch.object(reads, 'rough_ranges', side_effect=AssertionError('must not slice')):
            with patch.object(reads, 'batched_rough_inputs', side_effect=spool):
                self.assertEqual(self.rough([self.shard]), expected)
            with patch.object(reads, 'batched_rough_inputs', return_value=replay):
                self.assertEqual(self.rough([self.shard]), expected)
                self.words.write_bytes(b'changed\n')
                with self.assertRaises(tools.RoughScanError):
                    self.rough([self.shard])

    @patch.object(tools, '_SLICE_BYTES', 25)
    def test_tool_and_gzip_errors_never_become_misses(self):
        broken = self.file('broken.fa.gz', gzip.compress(self.shard.read_bytes())[:-3])
        with self.assertRaises(subprocess.CalledProcessError):
            self.rough([broken])
        with self.assertRaises(OSError):
            self.rough([self.root / 'missing.fa'])
        self.file('rg', b'#!/bin/sh\nexit 2\n').chmod(0o755)
        with patch.dict(os.environ, PATH=str(self.root) + ':' + os.environ['PATH']):
            with self.assertRaises(subprocess.CalledProcessError):
                self.rough([self.shard])
            for stage in ('rg-count', 'rg-fine'):
                with self.assertRaises(subprocess.CalledProcessError) as exc:
                    list(reads._rg_lines(stage, self.words, [self.shard], 4, self.root))
                self.assertEqual(exc.exception.returncode, 2)
        self.assertFalse(self.base._rough_misses)

    def test_mixed_one_lease_equals_separate_and_memoizes_per_platform(self):
        self.f.kmer_size, self.f.kmer_num = 4, 2
        self.f.write_kmer_filtering_log = lambda data: None
        for platform in ('hifi', 'ont'):
            self.file(platform + '_reads_part/a.fa', f'>{platform}\nACGTACGT\n'.encode())
        def run(platforms=None):
            a, b, log = self.f.kmerfilter_simplified_parallel('ACGTACGT', 'left', platforms)
            return [Path(p).read_bytes() if p else None for p in (a, b)], log
        h, hl = run(['hifi'])
        o, ol = run(['ont'])
        with patch.object(reads, 'run_parallel', wraps=tools.run_parallel) as launch:
            mixed, ml = run()
            self.assertEqual([c.args[0] for c in launch.call_args_list], ['rg-rough'])
        self.assertEqual(mixed, [h[0], o[1]])
        self.assertEqual(mixed, [b'>hifi\nACGTACGT\n', b'>ont\nACGTACGT\n'])
        self.assertEqual(ml, {k: (ol if k.startswith('ONT') else hl)[k] for k in hl})
        self.file('ont_reads_part/a.fa', b'>other\nCCCC\n')
        self.assertEqual(run()[0], [h[0], None])
        self.assertEqual(set(self.base._rough_misses), {('ont', 'left')})
        with patch.object(reads, '_scan_plain', wraps=reads._scan_plain) as scan:
            self.assertEqual(run()[0], [h[0], None])
            self.assertEqual(list(scan.call_args.args[0]), ['hifi'])

    def test_fused_counts_rc_palindrome_split_manifest_and_top_dedup(self):
        parts = [self.file('z.fa', b'>dup\nACGT' + b'G' * 404 + b'\n>z\nACGTATAT\n'),
                 self.file('a.fa', b'>dup other\nACGTGGGGGGGG\n>a\nACGTATAT\n')]
        words = ['ATAT', 'GGGG', 'CCCC', 'TTTA']
        counts = self.f._count_kmers_in_parts_using_rg(words, parts)
        gz = [self.file(p.name + '.gz', gzip.compress(p.read_bytes())) for p in parts]
        self.assertEqual(self.f._count_kmers_in_parts_using_rg(words, gz), counts)
        self.assertEqual(counts, {'ATAT': 4, 'GGGG': 103, 'CCCC': 103})
        def run(patterns):
            path, *stats = self.f._run_kmer_filter_for_platform('', 'left', parts, 'hifi',
                str(self.root), self.words, patterns, 4)
            return Path(path).read_bytes(), stats
        top = b'>dup\nACGT' + b'G' * 404 + b'\n'
        self.assertEqual(run(words), (b'>z\nACGTATAT\n>a\nACGTATAT\n' + top, [2, 1, 1, 2]))
        with patch.object(reads, '_rg_lines', wraps=reads._rg_lines) as rg:
            self.assertEqual(run(['GGGG']), (top, [0, 1, 0, 1]))
            self.assertEqual([c.args[0] for c in rg.call_args_list], ['rg-count'])
        self.assertEqual(run(['ACGT']), (b''.join(p.read_bytes() for p in parts), [4, 0, 1, 0]))

    def test_sliced_budget_and_bound_rg_workers(self):
        events = []
        def launch(argv, *, req_dict, stdout=None):
            cmd = argv(1) if callable(argv) else argv
            events.append((req_dict, cmd))
            return subprocess.run(cmd, stdout=stdout).returncode, None
        with patch.object(tools, '_SLICE_BYTES', 15), patch.object(reads.BrokerClient, 'from_env',
                return_value=NS(run_supervised=launch)):
            self.f._run_kmer_filter_for_platform('', 'left', [self.shard], 'hifi', str(self.root),
                                                 self.words, ['ACGT'], 4)
        self.assertEqual(events[0][0]['peak_bytes'], (64 + 128 * 4) << 20)
        self.assertEqual([r['stage'] for r, cmd in events][-2:], ['rg-count', 'rg-fine'])
        for req, cmd in events:
            if '-j' in cmd:
                self.assertEqual(cmd[cmd.index('-j') + 1], '1')

    def test_ripgrep_config_heading_separator_and_dash_filenames(self):
        cfg = self.file('rgrc', b'--heading\n--context-separator=SEP\n')
        f1 = self.file('-z.fa', b'>r1\nACGTATAT\n')
        f2 = self.file('a.fa', b'>r2\nACGTATAT\n')
        with patch.dict(os.environ, RIPGREP_CONFIG_PATH=str(cfg)):
            out, *stats = self.f._run_kmer_filter_for_platform('', 'left', [f1, f2], 'hifi',
                str(self.root), self.words, ['ATAT'], 4)
        self.assertEqual(Path(out).read_bytes(), b'>r1\nACGTATAT\n>r2\nACGTATAT\n')
        self.assertEqual(stats, [2, 0, 1, 0])

    @patch.object(tools, '_SLICE_BYTES', 12)
    def test_error_paths_clean_up_scripts_manifests_and_temp_count_dir(self):
        with patch.object(reads, 'run_parallel', side_effect=subprocess.CalledProcessError(2, 'rg-rough')):
            with self.assertRaises(subprocess.CalledProcessError):
                self.rough([self.shard])
        self.assertFalse((self.root / 'hifi_stage1.sh').exists())
        self.assertFalse((self.root / 'hifi_parts.txt').exists())

        def spool(platform, parts, patterns, private, **kwargs):
            shutil.copyfile(self.shard, Path(private) / (self.shard.name + '.raw'))
            return True
        with patch.object(reads, 'batched_rough_inputs', side_effect=spool), \
                patch.object(reads, 'run_parallel', side_effect=subprocess.CalledProcessError(2, 'rg-rough')):
            with self.assertRaises(subprocess.CalledProcessError):
                self.rough([self.shard])
        self.assertFalse((self.root / 'hifi_stage1.sh').exists())
        self.assertFalse((self.root / 'hifi_parts.txt').exists())

        with patch.object(reads, '_rg_lines', side_effect=subprocess.CalledProcessError(2, 'rg-count')):
            with self.assertRaises(subprocess.CalledProcessError):
                self.f._count_kmers_in_parts_using_rg(['ACGT'], [self.shard])
        self.assertFalse((self.root / 'temp_rg_counts').exists())

    @patch.object(tools, '_SLICE_BYTES', 12)
    def test_mixed_gz_and_plain_or_one_platform_spooled(self):
        gz = self.file('hifi.fa.gz', gzip.compress(self.shard.read_bytes()))
        ont = self.file('ont.fa', self.shard.read_bytes().replace(b'AAAA', b'GGGG'))
        groups = {'hifi': [gz], 'ont': [ont]}
        expected = {k: [Path(p).read_bytes() for p in v]
                    for k, v in self.f._rough_scans(groups, 'left', str(self.root), self.words, 1).items()}
        actual = {k: [Path(p).read_bytes() for p in v]
                  for k, v in self.f._rough_scans(groups, 'left', str(self.root), self.words, 4).items()}
        self.assertEqual(actual, expected)

        def spool_hifi_only(platform, parts, patterns, private, **kwargs):
            if platform == 'hifi':
                # Spools from batched_rough_inputs are pre-decompressed raw FASTA streams.
                shutil.copyfile(self.shard, Path(private) / (gz.name + '.raw'))
                return True
            return False
        with patch.object(reads, 'batched_rough_inputs', side_effect=spool_hifi_only):
            mixed_bound = {k: [Path(p).read_bytes() for p in v]
                           for k, v in self.f._rough_scans(groups, 'left', str(self.root), self.words, 4).items()}
        self.assertEqual(mixed_bound, expected)


class ProbeTests(Fixture):
    def make_bam(self, cases):
        self.f.selectNMAlignmentLengthratio = .1
        self.f.readsExtensionLength = 1000
        self.base.readsDict = {}
        path = str(self.root / 'in.bam')
        with pysam.AlignmentFile(path, 'wb', header={'SQ': [{'SN': 'seed', 'LN': 4000}]}) as bam:
            for name, mq, length, nm, qd, rd, el in cases:
                left = self.base.flag == 'left'
                before, after = (qd, el) if left else (el, qd)
                r = pysam.AlignedSegment(bam.header)
                r.query_name = name
                r.mapping_quality = mq
                r.query_sequence = 'A' * (before + length + after)
                r.reference_id = 0
                r.reference_start = 4000 - length - rd if left else rd
                r.cigartuples = [(op, n) for op, n in [(4, before), (0, length), (4, after)] if n]
                if nm is not None:
                    r.set_tag('NM', nm)
                bam.write(r)
                self.base.readsDict[name] = SeqRecord(Seq(r.query_sequence), id=name)
        return path

    def search(self, bam, platform, reference=False):
        outputs = [str(self.root / (('old' if reference else 'new') + suffix))
                   for suffix in ('.sel.bam', '.ext.bam', '.fa')]
        def legacy(path, prefix, *_):
            return lambda mq, al, edge: self.f._test_params_quick(path, prefix, mq, al, edge)
        with patch.object(self.f, '_extension_probe', legacy if reference else self.f._extension_probe), \
                patch.object(self.f, '_test_params_quick', wraps=self.f._test_params_quick) as disk, \
                patch.object(self.f, 'samFilter', wraps=self.f.samFilter) as select, \
                patch.object(self.f, 'extensionFinder', wraps=self.f.extensionFinder) as extend:
            result = self.f._binary_search_extension_reads(bam, *outputs, platform, 100)
            if not reference:
                self.assertEqual(disk.call_count, 0)
                self.assertEqual((select.call_count, extend.call_count), (1, 1) if Path(outputs[0]).exists() else (0, 0))
        return result, [Path(p).read_bytes() if Path(p).exists() else None for p in outputs]

    def test_disk_oracle_versus_memory_predicates_and_outputs(self):
        cases = [('used', 60, 3500, 1, 0, 0, 1200), ('nm', 60, 3000, 301, 0, 0, 1200),
                 ('short', 60, 499, 0, 1, 1, 1200), ('end', 20, 3000, 300, 10, 5, 999),
                 ('relaxed', 0, 700, 70, 21, 40, 1000), ('relaxed', 0, 700, 70, 21, 40, 1000),
                 ('late', 10, 3000, 10, 1, 41, 1000), ('far', 20, 3000, 300, 101, 0, 1600)]
        self.f.usedReads = ['used']
        timings = []
        for side in ('left', 'right'):
            self.base.flag = side
            bam = self.make_bam(cases)
            self.base.ont_readsDict = self.base.readsDict
            for platform, initial in [('hifi', 1000), ('ont', 10)]:
                with self.subTest(side=side, platform=platform), redirect_stdout(io.StringIO()):
                    self.f.readsExtensionLength = initial
                    probe = self.f._extension_probe(bam, platform, 0, 500)
                    for mq, al, edge in [(0, 500, 10), (0, 500, 40), (0, 700, 100), (0, 701, 40),
                                         (10, 3000, 50), (20, 3000, 10), (20, 3001, 100)]:
                        self.assertEqual(probe(mq, al, edge), self.f._test_params_quick(bam, platform, mq, al, edge))
                    start = time.perf_counter()
                    expected = self.search(bam, platform, True)
                    middle = time.perf_counter()
                    self.f.readsExtensionLength = initial
                    actual = self.search(bam, platform)
                    timings.append((middle - start, time.perf_counter() - middle))
                    self.assertEqual(actual, expected)
                    if initial == 1000:
                        self.assertEqual(actual[0], (True, 0, 0, 700, 40, ['end', 'relaxed']))
                    else:
                        # The strictest MQ/AL wins even though its final EL removes the probe hit.
                        self.assertEqual(actual[0], (False, 20, 1000, 3000, 10, []))
        print('Four tiny BAM searches (including final outputs): disk %.6fs memory %.6fs' %
              tuple(map(sum, zip(*timings))))

    def test_missing_nm_obeys_legacy_mq_dependent_filter(self):
        bam = self.make_bam([('first', 20, 3000, 10, 90, 0, 1200),
                             ('second', 0, 3000, 350, 90, 0, 1200),
                             ('last', 20, 3000, None, 0, 0, 1200)])
        with redirect_stdout(io.StringIO()):
            probe = self.f._extension_probe(bam, 'hifi', 0, 500)
            self.assertEqual(probe(0, 500, 10), 0)
            self.assertEqual(probe(20, 500, 10), 1)

    def test_reject_all_and_strict_missing_used_read(self):
        bam = self.make_bam([('missing', 20, 3000, 300, 0, 0, 1000)])
        self.f.usedReads = ['missing']
        with redirect_stdout(io.StringIO()):
            self.assertEqual(self.search(bam, 'hifi'), self.search(bam, 'hifi', True))
            self.base.readsDict.clear()
            with self.assertRaises(KeyError):
                self.f._extension_probe(bam, 'hifi', 0, 500)
            self.f.strict_tools = False
            self.assertEqual(self.f._extension_probe(bam, 'hifi', 0, 500)(0, 500, 100), 0)

    def test_checked_fai_fast_path_and_mutation(self):
        bam = self.make_bam([('ok', 20, 3000, 2, 0, 0, 1200), ('no', 20, 3000, 2, 0, 0, 1)])
        fa = self.file('reads.fa', b'>ok\n' + b'A' * 4200 + b'\n>no\n' + b'A' * 3001 + b'\n')
        store = self.base.readsDict = FaiReadStore(str(fa), directory=str(self.root))
        self.addCleanup(store.close)
        with patch.object(FaiReadStore, '__getitem__', autospec=True, side_effect=FaiReadStore.__getitem__) as get:
            probe = self.f._extension_probe(bam, 'hifi', 0, 500)
            for edge in (10, 50, 100):
                self.assertEqual(probe(0, 500, edge), 1)
            get.assert_called_once_with(store, 'ok')
            fa.write_bytes(fa.read_bytes() + b'>added\nAA\n')
            with self.assertRaises(ReadStoreIntegrityError):
                probe(0, 500, 10)

    def test_edge_below_ten_zero_length_and_hardclip_reverse_parity(self):
        bam = self.make_bam([('ok', 20, 3000, 2, 0, 0, 1200)])
        outputs = [str(self.root / ('e' + s)) for s in ('.sel.bam', '.ext.bam', '.fa')]
        with redirect_stdout(io.StringIO()):
            self.assertEqual(self.f._binary_search_extension_reads(bam, *outputs, 'hifi', 5),
                             (False, 0, 10, 500, 5, []))

        # Zero-length alignment with sAlignmentLength=0 must not raise ZeroDivisionError.
        zero_rec = NS(is_unmapped=False, mapping_quality=60, tags=[('NM', 0)],
                      query_length=0, query_alignment_sequence='')
        self.assertEqual(list(self.f._sam_candidates([zero_rec], 0, 0, 0.1, probe=True)), [])
        missing_nm_rec = NS(is_unmapped=False, mapping_quality=60, tags=[],
                            query_length=500, query_alignment_length=500)
        with self.assertRaises(reads._MissingNM):
            list(self.f._sam_candidates([missing_nm_rec], 0, 500, 0.1, probe=True))

        # Hard-clipped + reverse-strand BAM record with FaiReadStore must match disk oracle.
        self.base.flag = 'left'
        self.f.selectNMAlignmentLengthratio = 0.1
        self.f.readsExtensionLength = 1000
        full_seq = 'C' * 15 + 'A' * 1200 + 'G' * 1800 + 'T' * 1200
        rc_full = str(Seq(full_seq).reverse_complement())
        fa = self.file('hc.fa', f'>hc_rev\n{full_seq}\n'.encode())
        store = self.base.readsDict = FaiReadStore(str(fa), directory=str(self.root))
        self.addCleanup(store.close)
        hc_bam = str(self.root / 'hc.bam')
        with pysam.AlignmentFile(hc_bam, 'wb', header={'SQ': [{'SN': 'seed', 'LN': 4000}]}) as out_bam:
            r = pysam.AlignedSegment(out_bam.header)
            r.query_name = 'hc_rev'
            r.flag = 16  # reverse strand
            r.mapping_quality = 60
            # Hard-clip first 10 bp of rc_full, align next 3000 bp, soft-clip tail 1205 bp
            r.query_sequence = rc_full[10:]
            r.reference_id = 0
            r.reference_start = 1000
            r.cigartuples = [(5, 10), (0, 3000), (4, len(rc_full) - 3010)]
            r.set_tag('NM', 0)
            out_bam.write(r)
        with redirect_stdout(io.StringIO()):
            probe = self.f._extension_probe(hc_bam, 'hifi', 0, 500)
            for edge in (5, 10, 20):
                self.assertEqual(probe(20, 3000, edge), self.f._test_params_quick(hc_bam, 'hifi', 20, 3000, edge))
            self.assertEqual(probe(20, 3000, 10), 1)


def legacy_merge(intervals):
    ordered = sorted(intervals, key=lambda pair: pair[0])
    for i, _ in enumerate(ordered):
        j = i + 1
        while j < len(ordered):
            a, b = ordered[i]
            c, d = ordered[j]
            x, y = range(a, b + 1), range(c, d + 1)
            if sorted(set(x) & set(y)):
                union = sorted(set(x) | set(y))
                ordered[i] = [union[0], union[-1]]
                ordered.pop(j)
            else:
                j += 1
    result = [pair for pair in ordered if pair[0] != pair[1]]
    return result, sum(b - a + 1 for a, b in result)


class ContigTests(Fixture):
    def setUp(self):
        super().setUp()
        self.c = object.__new__(FindExtensionContigs)
        self.c.extensionReads = self.f
        self.c.strict_tools = True
        self.f.roundInput.inputSeq = str(self.file('seed.fa', b'>seed\nACGT\n'))

    def test_merge_random_parity_and_microbenchmark(self):
        rng = random.Random(173)
        cases = [[], [[1, 1]], [[2, 6], [6, 9], [10, 12]], [[0, 4], [0, 4], [1, 3]],
                 [[3, 6], [4, 2], [4, 4], [5, 7]], [(1, 5), (1, 1), (8, 6)]]
        for _ in range(1000):
            cases.append([[rng.randrange(-5, 20), rng.randrange(-5, 20)] for _ in range(rng.randrange(16))])
        for case in cases:
            self.assertEqual(self.c.merge(case), legacy_merge(case), case)
        big = [[i * 50001, i * 50001 + 49999] for i in range(10)]
        start = time.perf_counter()
        old = legacy_merge(big)
        legacy = time.perf_counter() - start
        start = time.perf_counter()
        for _ in range(1000):
            new = self.c.merge(big)
        sweep = (time.perf_counter() - start) / 1000
        self.assertEqual(new, old)
        self.assertLess(sweep * 100, legacy)
        print('10 x 50 kb intervals: legacy %.6fs sweep %.9fs (%.0fx)' % (legacy, sweep, legacy / sweep))

    def test_nucmer_flags_cap_cache_and_broker_grant(self):
        seed = self.f.roundInput.inputSeq
        for text, option in [(' -t, --threads=NUM  Use NUM threads', '--threads'),
                             (' -t INT  Worker threads', '-t'), (' -t  generate tags', None)]:
            gap._nucmer_thread_flag.cache_clear()
            with patch.object(gap, 'shell_command', return_value=0) as shell, \
                    patch.object(subprocess, 'run', return_value=NS(stdout=text)) as help_cmd:
                gap.mummer(seed, seed, 'test')
                help_cmd.assert_not_called()
                self.assertEqual(shell.call_args_list[0].args[0], f'nucmer -c 90 -l 40 -p test {seed} {seed}')
                for _ in range(2):
                    gap.mummer(seed, seed, 'test', threads=96)
                help_cmd.assert_called_once()
                cmd = shell.call_args_list[3].args[0]
                self.assertIn(f'{option} 16' if option else 'nucmer -c', cmd)
        gap._nucmer_thread_flag.cache_clear()
        def supervise(argv, *, req_dict):
            self.assertEqual(req_dict['desired_cpu'], 6)
            self.assertEqual(argv(2)[1:3], ['--threads', '2'])
            return 0, None
        with patch.object(gap, '_nucmer_thread_flag', return_value='--threads'), \
                patch.object(gap, 'round_threads', return_value=6), patch.object(gap, 'shell_command', return_value=0), \
                patch.object(gap.BrokerClient, 'from_env', return_value=NS(run_supervised=supervise)):
            gap.mummer(seed, seed, 'test', strict=True, threads=96)

    def test_nucmer_flag_cache_invalidates_when_binary_replaced_at_same_path(self):
        seed = self.f.roundInput.inputSeq
        fake = self.file('nucmer', b'#!/bin/sh\necho " -t, --threads=NUM  threads"\n')
        fake.chmod(0o755)
        gap._nucmer_thread_flag.cache_clear()
        with patch.dict(os.environ, PATH=str(self.root) + ':' + os.environ['PATH']), \
                patch.object(gap, 'shell_command', return_value=0) as shell:
            gap.mummer(seed, seed, 'test', threads=8)
            self.assertIn('--threads 8', shell.call_args_list[0].args[0])
            # Replace executable at the same path with a single-threaded variant.
            replacement = self.file('nucmer.new', b'#!/bin/sh\necho " -t  tags only"\n')
            replacement.chmod(0o755)
            os.replace(replacement, fake)
            gap.mummer(seed, seed, 'test', threads=8)
            self.assertNotIn('--threads', shell.call_args_list[3].args[0])
            self.assertNotIn('-t ', shell.call_args_list[3].args[0])

    @unittest.skipUnless(all(shutil.which(t) for t in ('nucmer', 'delta-filter', 'show-coords')), 'native tiny oracle')
    def test_tiny_native_coords_equal_with_threads(self):
        rng = random.Random(651)
        seq = bytes(rng.choices(b'ACGT', k=3000))
        ref = self.file('ref.fa', b'>ref\n' + seq + b'\n')
        queries = self.file('qs.fa', b''.join(b'>q%d\n' % i + seq[i//2:1600+i//2] + b'\n' for i in range(32)))
        def align(n):
            return Path(gap.mummer(str(ref), str(queries), str(self.root / str(n)), strict=True, threads=n)).read_bytes()
        baseline = align(1)
        self.assertTrue(baseline)
        self.assertEqual(align(4), baseline)

    def test_coords_cache_reuse_path_replacement_and_overwrite(self):
        def row(name):
            return f'1\t4000\t1\t4000\t4000\t4000\t97\t4000\t4020\t0\t0\tseed\t{name}\n'.encode()
        p = self.file('solid.coords', row('one'))
        self.c.potentialExtensionContigsAln = str(p)
        self.c.selectContigDistance, self.c.selectContigAlnLength = 10, 1000
        with patch('builtins.open', wraps=open) as opened:
            for threshold in range(100, 79, -1):
                self.c.contigAlnFilter(threshold)
                self.assertEqual(bool(self.c.selectExtensionContigsAln), threshold <= 97)
            self.assertEqual(opened.call_count, 1)
        stamp = p.stat().st_mtime_ns
        os.replace(self.file('replacement', row('two')), p)
        os.utime(p, ns=(stamp, stamp))
        self.c.contigAlnFilter(90)
        self.assertEqual(list(self.c.potentialExtensionContigsAlnDict), ['two'])
        self.c.potentialExtensionContigsAln = str(self.file('fuzzy.coords', row('new')))
        self.c.contigAlnFilter(90)
        self.assertEqual(list(self.c.potentialExtensionContigsAlnDict), ['new'])
        self.file('fuzzy.coords', row('other'))
        self.c.contigAlnFilter(90)
        self.assertEqual(list(self.c.potentialExtensionContigsAlnDict), ['other'])

    def test_readcommon_deduplicates_prefilter_preserves_fasta_order(self):
        self.f.extensionReads = str(self.file('reads.fa', b'>b\nCCCC\n>no\nAAAA\n>a\nGGGG\n'))
        self.c.data_type, self.f.extensionReadsNum = 'hifi', 3
        coords = self.file('temp3_prefilter.coords', b'row\ta\nrow\tb\nrow\ta\n')
        def mapper(*args, **kwargs):
            self.assertEqual((self.root / 'filtered_reads.fa').read_bytes(), b'>b\nCCCC\n>a\nGGGG\n')
            self.file('all_vs_all.paf', b'')
            return NS(returncode=0)
        with patch.object(gap, 'mummer', return_value=str(coords)) as align, patch.object(subprocess, 'run', mapper):
            self.c.readCommon()
            self.assertEqual(align.call_args.kwargs['threads'], 4)
