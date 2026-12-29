"""Tiny synthetic junction windows and mapper stubs; no production reads."""
from concurrent.futures import ThreadPoolExecutor
import errno
import io
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import JunctionRepair as jr
import ResourceLeaseClient as leases
from ExtensionFamilies import Connection, Version


def paf(name, target, size, start, span, *, cs=True, mapq=60):
    row = [name, span, 0, span, '+', target, size, start, start + span, span, span, mapq, 'tp:A:P']
    if cs:
        row.append(f'cs:Z::{span}')
    return '\t'.join(map(str, row)) + '\n'


class Screen:
    def __init__(self, text):
        self.stdout = io.StringIO(text)

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.stdout.close()

    def wait(self):
        return 0


class WindowTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.ref = self.fa('protected', 'A' * 30000)
        self.reads = self.fa('read', 'A' * 1000)
        self.verifier = jr.BoundaryVerifier(SimpleNamespace(thread=5), [], self.root)
        self.verifier.tool = 'fake'
        self.verifier.WINDOW_SCREEN_THRESHOLD_BYTES = 0
        self.verifier.sources = [(p, self.reads, None) for p in ('hifi', 'ont')]

    def fa(self, name, seq):
        path = self.root / (name + '.fa')
        path.write_text(f'>{name}\n{seq}\n')
        return path

    def large_gap(self, tandem):
        # Both flanks are 12 kb; neither includes the join at coordinate 62000.
        draft = 'A' * 12000 + 'GT' * 24750 + 'T' * 500 + 'G' * 500 + 'GT' * 24750 + 'C' * 12000
        cut = 62000
        seeds = [('L', 'rightward', self.fa('L', draft[:12000])),
                 ('R', 'leftward', self.fa('R', draft[-12000:]))]
        left = Version.capture('L', 1, self.fa('lv', draft[:cut]))
        right = Version.capture('R', 1, self.fa('rv', draft[cut-3000:]))
        evidence = {'requires_seam_read_support': True}
        if tandem:
            probes = [(i, draft[cut+i:cut+i+31]) for i in (-8000, 0, 8100)]
            evidence.update(tandem_cuts=[cut, 3000], seam_probes=probes, certificates=[])
        candidate = Connection('L', 1, 'R', 1, 100., 3000, 0, cut-3000, cut, 0, 3000, evidence)
        names = ['L0', 'L1', 'S0', 'S1'] + [f'R{i:02}' for i in range(30)]
        self.reads.write_text(''.join(f'>{name}\nAAAA\n' for name in names))
        base = SimpleNamespace(thread=1, reads_info={'working_hifi': str(self.reads)})
        verifier = jr.BoundaryVerifier(base, seeds, self.root / 'junctions')
        verifier.tool = 'fake'
        verifier.WINDOW_SCREEN_THRESHOLD_BYTES = 0
        verifier.MAX_SCREEN_CANDIDATES = 6

        def screen(cmd, **kwargs):
            self.assertEqual(cmd[1:-2], ['-x', 'map-hifi', '-U', '40,50', '--secondary=no', '-t', '1'])
            seam = draft[51900:72231] if tandem else draft[55000:69000]
            self.assertEqual(Path(cmd[-2]).read_text().splitlines(), [
                '>w0', draft[2500:21500], '>w1', seam, '>w2', draft[102500:121500]])
            # A monolithic ranking would reserve every slot for the right flank.
            return Screen(''.join(paf(n, 'w2', 19000, 0, 19000, cs=False) for n in reversed(names[4:])) +
                          ''.join(paf(n, 'w1', len(seam), 3000, 2000, cs=False) for n in names[2:4]) +
                          ''.join(paf(n, 'w0', 19000, 9000, 1500, cs=False, mapq=0) for n in names[:2]))

        def align(cmd, stdout, **kwargs):
            self.assertNotIn('-U', cmd)
            self.assertIn('--cs=long', cmd)
            if 'asm20' in cmd:
                payload = paf('L', 'draft', len(draft), 0, 12000) + paf('R', 'draft', len(draft), 112000, 12000)
            else:
                self.assertEqual(cmd[1:-2], ['-x', 'map-hifi', '-c', '--cs=long', '--secondary=no', '-t', '1'])
                self.assertEqual(Path(cmd[-2]).read_text(), '>protected\n' + draft + '\n')
                self.assertEqual(Path(cmd[-1]).read_text().splitlines()[::2], ['>' + n for n in names[:6]])
                coords = {'L': (8000, 6000), 'R': (110000, 6000), 'S': (53000, 18000)}
                payload = ''.join(paf(n, 'protected', len(draft), *coords[n[0]]) for n in names[:6])
                payload += paf('interior', 'protected', len(draft), 35000, 3000)
            stdout.write(payload.encode())

        with patch.object(jr.subprocess, 'Popen', side_effect=screen), \
             patch.object(jr.subprocess, 'run', side_effect=align), \
             patch.object(jr, 'consensus_proposals', wraps=jr.consensus_proposals) as propose:
            hit, reason = verifier(candidate, left, right, self.root)
        self.assertIsNotNone(hit, reason)
        plan = jr.load_plan(hit.evidence)
        self.assertEqual(jr.plan_sequence(plan), draft)
        if tandem:
            self.assertEqual(plan['summary']['tandem_seam']['reads'], ['S0', 'S1'])
        rows = propose.call_args.args[1]
        self.assertEqual([r['ts'] for _, r in rows], [8000, 8000, 53000, 53000, 110000, 110000])
        for side, start, base in [('L', 11900, 'A'), ('R', 100, 'C')]:
            edit = dict(start0=start, end0=start+1, original=base, proposed='T')
            vote, = jr.read_support(draft, [edit], rows, side=side, left_length=12000, gap_length=100000)
            self.assertEqual(vote['ref_reads'], 2)

    def test_large_gap_tandem_seam_and_distant_probes(self):
        self.large_gap(True)

    def test_large_gap_non_tandem_seam_requires_interior_reads(self):
        self.large_gap(False)

    @unittest.skipUnless(shutil.which('minimap2'), 'minimap2 required')
    def test_tiny_native_disjoint_screen_matches_exact_full_mapping(self):
        dna = ''.join(random.Random(709).choices('ACGT', k=30000))
        self.fa('protected', dna)
        self.reads.write_text(''.join(f'>r{i}\n{dna[i:i+3000]}\n' for i in (2000, 8000, 13000, 24000)))
        self.verifier.tool = self.verifier.native_tool
        self.verifier.base.thread = 1
        windows = [(3000, 4000), (14000, 15000), (25000, 26000)]
        for preset in ('map-hifi', 'map-ont'):
            with self.subTest(preset=preset):
                full = self.verifier._align(self.root, 'full-' + preset, self.ref, self.reads, preset)
                rows = []
                subset = self.verifier._align_window(self.root, 'win-' + preset, self.ref, self.reads,
                                                     preset, windows=windows, records=rows)
                expected = [r for r in jr.paf_records(full) if r['name'] != 'r8000']
                self.assertEqual([r['ts'] for r in expected], [2000, 13000, 24000])
                self.assertEqual(list(jr.paf_records(subset)), expected)
                self.assertEqual([r for _, r in rows], expected)

    def test_padded_windows_merge_but_exact_filter_and_receipts_use_requested_intervals(self):
        def screen(cmd, **kwargs):
            self.assertEqual(Path(cmd[-2]).read_text(), '>protected\n' + 'A' * 11000 + '\n')
            return Screen(paf('read', 'protected', 11000, 2000, 1000, cs=False))

        def exact(cmd, stdout, **kwargs):
            stdout.write(''.join(paf(str(pos), 'protected', 30000, pos, 1000)
                                 for pos in (5000, 7500, 11000)).encode())

        args = self.root, 'test', self.ref, self.reads, 'map-hifi'
        windows = [(10000, 12000), (5000, 6000)]
        with patch.object(jr.subprocess, 'Popen', side_effect=screen) as proc, \
             patch.object(jr.subprocess, 'run', side_effect=exact):
            for order in (windows, reversed(windows)):
                rows = []
                self.verifier._align_window(*args, windows=order, records=rows)
                self.assertEqual([r['ts'] for _, r in rows], [5000, 11000])
            with self.assertRaisesRegex(ValueError, 'Completed junction alignment changed'):
                self.verifier._align_window(*args, window=(5000, 12000))
            with patch.object(jr, 'WING_MINIMIZER_BOUNDS', '40,51'), \
                 self.assertRaisesRegex(ValueError, 'Completed junction alignment changed'):
                self.verifier._align_window(*args, windows=windows)
            proc.assert_called_once()

    def test_split_names_and_sparse_windows_lend_unused_slots(self):
        targets = {'w0': ((500, 3000), 0), 'w1': ((10500, 13000), 10000)}
        rows = [paf(n, key, 3500, 500, 1500, cs=False) for key, names in
                [('w0', ['a', 'a']), ('w1', list('abcdef'))] for n in names]
        for order in (rows, reversed(rows)):
            selected = jr._screen_candidates(order, None, 0, 650, 20, 4, 500, targets=targets)
            self.assertEqual(selected, set('abcd'))
        with self.assertRaisesRegex(ValueError, 'screen target'):
            jr._screen_candidates([paf('a', 'w9', 3000, 500, 1000)], None, 0, 650, 20, 4, targets=targets)

    def test_parallel_tandem_verification_is_ordered_and_budgeted(self):
        barrier = threading.Barrier(2, timeout=5)
        done = threading.Event()
        shares = {}

        def align(root, name, reference, reads, preset, *, window, threads, records, **kwargs):
            self.assertEqual(window, (3900, 15000))
            shares[preset] = threads
            barrier.wait()
            if preset == 'map-hifi':
                self.assertTrue(done.wait(5))
            records.append((preset, name))
            done.set()

        with patch.object(self.verifier, '_align_window', side_effect=align), \
             patch.object(jr, 'exact_seam_witnesses') as witness:
            self.verifier._verify_tandem_seam(self.root, 'A' * 30000, 10000, [(-6000, 'A' * 31)])
        self.assertEqual(shares, {'map-hifi': 3, 'map-ont': 2})
        self.assertEqual(witness.call_args.args[1], [('map-hifi', 'tandem-seam-hifi'),
                                                   ('map-ont', 'tandem-seam-ont')])

    def test_managed_mapper_does_not_expand_each_share_to_the_whole_grant(self):
        # Exercise the actual Python launch adapter with a shell stub, not minimap2.
        budget = self.root / 'budget'
        budget.write_text('8 2 1')
        mapper = self.root / 'minimap2'
        mapper.write_text('#!/bin/sh\nwhile [ "$1" != -t ]; do shift; done\necho "cpu:$2" >&2\n'
                          "printf 'read\\t1000\\t0\\t1000\\t+\\tprotected\\t30000\\t0\\t1000\\t1000\\t1000\\t60\\tcs:Z::1000\\n'\n")
        mapper.chmod(0o755)
        self.verifier.tool = str(Path(leases.__file__).resolve())
        self.verifier.base.thread = 4
        with patch.dict(os.environ, {'PATH': str(self.root) + os.pathsep + os.environ['PATH'],
                                     'DEGAP_GAP_BUDGET': str(budget)}, clear=True), \
             patch('DirectBridge._available_memory_bytes', return_value=32 << 30):
            rows = self.verifier._align_sources(self.root, 'support-', self.ref, windows=[(0, 1000)])
            self.assertEqual(os.environ['DEGAP_GAP_BUDGET'], str(budget))
        self.assertEqual([p for p, r in rows], ['hifi', 'ont'])
        for platform in ('hifi', 'ont'):
            for suffix in ('.screen.stderr.log', '.stderr.log'):
                self.assertEqual((self.root / ('support-' + platform + suffix)).read_text().strip(), 'cpu:4')

    def test_serial_minimal_base_and_small_pool(self):
        self.verifier.base.thread = '1'
        self.verifier.WINDOW_SCREEN_THRESHOLD_BYTES = 10000

        def exact(cmd, stdout, **kwargs):
            self.assertEqual(cmd[cmd.index('-t') + 1], '1')
            self.assertNotIn('-U', cmd)
            stdout.write((paf('near', 'protected', 30000, 4000, 1000) +
                          paf('far', 'protected', 30000, 14000, 1000)).encode())

        with patch.object(jr, 'ThreadPoolExecutor', side_effect=AssertionError('no spare CPU')), \
             patch.object(jr.subprocess, 'run', side_effect=exact):
            rows = self.verifier._align_sources(self.root, 'support-', self.ref, window=(4000, 5000))
        self.assertEqual([(p, r['name']) for p, r in rows], [('hifi', 'near'), ('ont', 'near')])

    def test_concurrent_cache_publish_and_replay_single_window(self):
        barrier = threading.Barrier(2, timeout=5)
        roots = [self.root / str(i) for i in range(3)]
        for folder in roots:
            folder.mkdir()

        def screen(cmd, **kwargs):
            barrier.wait()
            return Screen(paf('read', 'protected', 3000, 0, 1000, cs=False))

        def exact(cmd, stdout, **kwargs):
            stdout.write(paf('read', 'protected', 30000, 0, 1000).encode())

        def run(folder):
            rows = []
            self.verifier._align_window(folder, 'win', self.ref, self.reads, 'map-hifi', (0, 1000), records=rows)
            return rows

        with patch.object(jr.subprocess, 'Popen', side_effect=screen) as proc, \
             patch.object(jr.subprocess, 'run', side_effect=exact), ThreadPoolExecutor(2) as pool:
            a, b = pool.map(run, roots[:2])
            self.assertEqual(a, b)
            self.assertEqual(a, run(roots[2]))
            self.assertEqual(proc.call_count, 2)
        shared, = (self.root / '_window_cache').glob('*.paf')
        self.assertEqual(jr.read_json(shared.with_suffix('.json')),
                         {'sha256': jr.digest(shared), 'identity': shared.stem})
        self.assertFalse(list(self.root.rglob('*.pending')))

    def test_parallel_failure_cleans_pending_and_keeps_successful_platform(self):
        def screen(cmd, **kwargs):
            return Screen(paf('read', 'protected', 3000, 0, 1000, cs=False))

        for threshold in (0, 10000):
            with self.subTest(threshold=threshold):
                barrier = threading.Barrier(2, timeout=5)
                folder = self.root / str(threshold)
                folder.mkdir()
                self.verifier.WINDOW_SCREEN_THRESHOLD_BYTES = threshold

                def exact(cmd, stdout, **kwargs):
                    barrier.wait()
                    if 'map-ont' in cmd:
                        stdout.write(b'partial')
                        raise subprocess.CalledProcessError(42, cmd)
                    stdout.write(paf('read', 'protected', 30000, 0, 1000).encode())

                with patch.object(jr.subprocess, 'Popen', side_effect=screen), \
                     patch.object(jr.subprocess, 'run', side_effect=exact), \
                     self.assertRaises(subprocess.CalledProcessError) as error:
                    self.verifier._align_sources(folder, 'support-', self.ref, windows=[(0, 1000)])
                self.assertEqual(error.exception.returncode, 42)
                self.assertTrue((folder / 'support-hifi.json').exists())
                self.assertFalse((folder / 'support-ont.json').exists())
                self.assertFalse((folder / 'support-ont.paf').exists())
                self.assertFalse(list(self.root.rglob('*.pending')))

    def test_parallel_failure_hifi_fails_while_ont_succeeds(self):
        def screen(cmd, **kwargs):
            return Screen(paf('read', 'protected', 3000, 0, 1000, cs=False))

        barrier = threading.Barrier(2, timeout=5)
        folder = self.root / 'hifi_fail'
        folder.mkdir()

        def exact(cmd, stdout, **kwargs):
            barrier.wait()
            if 'map-hifi' in cmd:
                stdout.write(b'partial')
                raise subprocess.CalledProcessError(17, cmd)
            stdout.write(paf('read', 'protected', 30000, 0, 1000).encode())

        with patch.object(jr.subprocess, 'Popen', side_effect=screen), \
             patch.object(jr.subprocess, 'run', side_effect=exact), \
             self.assertRaises(subprocess.CalledProcessError) as error:
            self.verifier._align_sources(folder, 'support-', self.ref, windows=[(0, 1000)])
        self.assertEqual(error.exception.returncode, 17)
        self.assertTrue((folder / 'support-ont.json').exists())
        self.assertFalse((folder / 'support-hifi.json').exists())
        self.assertFalse((folder / 'support-hifi.paf').exists())
        self.assertFalse(list(self.root.rglob('*.pending')))

    def test_concurrent_broker_and_budget_admission_splits_without_oversubscription(self):
        from tests.test_degap_grants_and_batch_scan import start_broker
        budget = self.root / 'budget'
        budget.write_text('8 2 1')
        mapper = self.root / 'minimap2'
        mapper.write_text('#!/bin/sh\nwhile [ "$1" != -t ]; do shift; done\necho "cpu:$2" >&2\n'
                          "printf 'read\\t1000\\t0\\t1000\\t+\\tprotected\\t30000\\t0\\t1000\\t1000\\t1000\\t60\\tcs:Z::1000\\n'\n")
        mapper.chmod(0o755)
        self.verifier.tool = str(Path(leases.__file__).resolve())
        self.verifier.base.thread = 4
        server = start_broker(self)
        env = {
            'PATH': str(self.root) + os.pathsep + os.environ['PATH'],
            'DEGAP_GAP_BUDGET': str(budget),
            'CGAT_RESOURCE_BROKER': os.environ['CGAT_RESOURCE_BROKER'],
            'CGAT_RESOURCE_TOKEN': os.environ['CGAT_RESOURCE_TOKEN'],
            'CGAT_RESOURCE_SCOPE': os.environ['CGAT_RESOURCE_SCOPE'],
        }
        with patch.dict(os.environ, env, clear=True), \
             patch('DirectBridge._available_memory_bytes', return_value=32 << 30):
            rows = self.verifier._align_sources(self.root, 'broker-', self.ref, windows=[(0, 1000)])
            self.assertEqual(os.environ['DEGAP_GAP_BUDGET'], str(budget))
        self.assertEqual([p for p, _ in rows], ['hifi', 'ont'])
        reqs = [r for op, r in server.events if op == 'request']
        self.assertEqual(len(reqs), 4)
        self.assertTrue(all(r['stage'] == 'junction-mapping' and r['desired_cpu'] == 4 for r in reqs))
        self.assertFalse(server.live)
        for platform in ('hifi', 'ont'):
            for suffix in ('.screen.stderr.log', '.stderr.log'):
                self.assertIn('[grant]', (self.root / ('broker-' + platform + suffix)).read_text())

    def test_window_cache_handles_lockless_fs_corrupt_cache_and_readonly_dir(self):
        def screen(cmd, **kwargs):
            return Screen(paf('read', 'protected', 3000, 0, 1000, cs=False))

        def exact(cmd, stdout, **kwargs):
            stdout.write(paf('read', 'protected', 30000, 0, 1000).encode())

        # Lockless filesystem (ENOLCK / EOPNOTSUPP / ENOSYS) must degrade cleanly without corruption.
        for idx, code in enumerate((errno.ENOLCK, errno.EOPNOTSUPP, errno.ENOSYS)):
            with self.subTest(errno=code):
                d1, d2 = self.root / f'nolock_{code}_1', self.root / f'nolock_{code}_2'
                d1.mkdir(); d2.mkdir()
                win = (0, 1000 + idx)
                with patch.object(jr.fcntl, 'flock', side_effect=OSError(code, 'unsupported')), \
                     patch.object(jr.subprocess, 'Popen', side_effect=screen) as proc, \
                     patch.object(jr.subprocess, 'run', side_effect=exact):
                    r1, r2 = [], []
                    self.verifier._align_window(d1, 'win', self.ref, self.reads, 'map-hifi', win, records=r1)
                    self.verifier._align_window(d2, 'win', self.ref, self.reads, 'map-hifi', win, records=r2)
                    self.assertEqual(r1, r2)
                    self.assertEqual(len(r1), 1)
                    proc.assert_called_once()

        # Corrupt shared cache PAF (even with matching sha256) must self-heal without mutating records.
        shared_paf = next(p for p in sorted((self.root / '_window_cache').glob('*.paf'))
                          if p.stem == jr.read_json(self.root / f'nolock_{errno.ENOLCK}_1' / 'win.json')['identity'])
        shared_json = shared_paf.with_suffix('.json')
        shared_paf.write_text('malformed-line\n')
        jr.atomic_json(shared_json, {'identity': shared_paf.stem, 'sha256': jr.digest(shared_paf)})
        d3 = self.root / 'heal'
        d3.mkdir()
        r3 = []
        with patch.object(jr.subprocess, 'Popen', side_effect=screen) as proc, \
             patch.object(jr.subprocess, 'run', side_effect=exact):
            self.verifier._align_window(d3, 'win', self.ref, self.reads, 'map-hifi', (0, 1000), records=r3)
            self.assertEqual(len(r3), 1)
            proc.assert_called_once()
        self.assertEqual(jr.read_json(shared_json)['sha256'], jr.digest(shared_paf))

        # Read-only _window_cache: hits still replay cleanly; misses compute locally and skip publish.
        cache_dir = self.root / '_window_cache'
        cache_dir.chmod(0o555)
        self.addCleanup(lambda: cache_dir.chmod(0o755))
        d4, d5 = self.root / 'ro_hit', self.root / 'ro_miss'
        d4.mkdir(); d5.mkdir()
        r4, r5 = [], []
        with patch.object(jr.subprocess, 'Popen', side_effect=screen) as proc, \
             patch.object(jr.subprocess, 'run', side_effect=exact):
            self.verifier._align_window(d4, 'win', self.ref, self.reads, 'map-hifi', (0, 1000), records=r4)
            self.assertEqual(len(r4), 1)
            proc.assert_not_called()
            self.verifier._align_window(d5, 'win', self.ref, self.reads, 'map-ont', (0, 1000), records=r5)
            self.assertEqual(len(r5), 1)
            proc.assert_called_once()
        self.assertTrue((d5 / 'win.json').exists())
        # Missing _window_cache inside a read-only verifier directory still computes into writable root.
        ro_base = self.root / 'ro_base'
        ro_base.mkdir()
        ro_base.chmod(0o555)
        self.addCleanup(lambda: ro_base.chmod(0o755))
        ro_verifier = jr.BoundaryVerifier(SimpleNamespace(thread=1), [], ro_base)
        ro_verifier.tool = 'fake'
        ro_verifier.WINDOW_SCREEN_THRESHOLD_BYTES = 0
        d6 = self.root / 'ro_missing_cache'
        d6.mkdir()
        r6 = []
        with patch.object(jr.subprocess, 'Popen', side_effect=screen) as proc, \
             patch.object(jr.subprocess, 'run', side_effect=exact):
            ro_verifier._align_window(d6, 'win', self.ref, self.reads, 'map-hifi', (0, 1000), records=r6)
            self.assertEqual(len(r6), 1)
            proc.assert_called_once()
        self.assertTrue((d6 / 'win.json').exists())
        self.assertFalse((ro_base / '_window_cache').exists())
        self.assertFalse(list(self.root.rglob('*.pending')))

    def test_boundary_edge_cases_zero_gap_short_flanks_multiref_and_out_of_range(self):
        # Inverted windows and conflicting paf_records args fail closed.
        with self.assertRaisesRegex(ValueError, 'Invalid junction support window'):
            self.verifier._align_window(self.root, 'inv', self.ref, self.reads, 'map-hifi', (5000, 1000))
        sample_paf = self.root / 'sample.paf'
        sample_paf.write_text(paf('r', 'protected', 30000, 0, 1000))
        with self.assertRaisesRegex(ValueError, 'at most one'):
            list(jr.paf_records(sample_paf, window=(0, 1000), windows=[(0, 1000)]))

        # Completely out-of-range window skips screen invocation and writes empty PAF.
        d_oor = self.root / 'oor'
        d_oor.mkdir()
        rows = []
        with patch.object(jr.subprocess, 'Popen', side_effect=AssertionError('empty slice should not run')):
            self.verifier._align_window(d_oor, 'oor', self.ref, self.reads, 'map-hifi', (50000, 51000), records=rows)
        self.assertEqual(rows, [])
        self.assertEqual((d_oor / 'oor.paf').read_text(), '')

        # Mixed valid + out-of-range disjoint windows writes only the non-empty slice.
        d_mix = self.root / 'mix'
        d_mix.mkdir()

        def mix_screen(cmd, **kwargs):
            lines = Path(cmd[-2]).read_text().splitlines()
            self.assertEqual(lines, ['>w0', 'A' * 3000])
            return Screen(paf('read', 'w0', 3000, 0, 1000, cs=False))

        def mix_exact(cmd, stdout, **kwargs):
            stdout.write(paf('read', 'protected', 30000, 0, 1000).encode())

        mix_rows = []
        with patch.object(jr.subprocess, 'Popen', side_effect=mix_screen), \
             patch.object(jr.subprocess, 'run', side_effect=mix_exact):
            self.verifier._align_window(d_mix, 'mix', self.ref, self.reads, 'map-hifi',
                                        windows=[(0, 1000), (50000, 51000)], records=mix_rows)
        self.assertEqual([r['name'] for _, r in mix_rows], ['read'])

        # Multi-record reference: single window uses full reference without slicing; disjoint raises.
        multi = self.root / 'multi.fa'
        multi.write_text('>c1\n' + 'A' * 5000 + '\n>c2\n' + 'C' * 5000 + '\n')
        d_multi = self.root / 'multi'
        d_multi.mkdir()
        with self.assertRaisesRegex(ValueError, 'one reference sequence'):
            self.verifier._align_window(d_multi, 'bad', multi, self.reads, 'map-hifi',
                                        windows=[(0, 1000), (8000, 9000)])

        def multi_screen(cmd, **kwargs):
            self.assertEqual(Path(cmd[-2]), multi)
            return Screen(paf('read', 'c1', 5000, 0, 1000, cs=False))

        def multi_exact(cmd, stdout, **kwargs):
            stdout.write(paf('read', 'c1', 5000, 0, 1000).encode())

        multi_rows = []
        with patch.object(jr.subprocess, 'Popen', side_effect=multi_screen), \
             patch.object(jr.subprocess, 'run', side_effect=multi_exact):
            self.verifier._align_window(d_multi, 'ok', multi, self.reads, 'map-hifi', (0, 1000), records=multi_rows)
        self.assertEqual([r['name'] for _, r in multi_rows], ['read'])

        # Zero-length gap + short flanks (< 1000 bp) clamp cleanly to [0, len(protected)].
        left_seq, right_seq = 'A' * 600, 'C' * 600
        draft = left_seq + right_seq
        seeds = [('L', 'rightward', self.fa('shortL', left_seq)),
                 ('R', 'leftward', self.fa('shortR', right_seq))]
        lv = Version.capture('L', 1, self.fa('shortLv', draft))
        rv = Version.capture('R', 1, self.fa('shortRv', draft))
        cand = Connection('L', 1, 'R', 1, 100., 1200, 0, 0, 1200, 0, 1200, {'requires_seam_read_support': True})
        reads = self.fa('short_reads', '>r0\nAAAA\n>r1\nAAAA\n')
        bv = jr.BoundaryVerifier(SimpleNamespace(thread=1, reads_info={'working_hifi': str(reads)}),
                                 seeds, self.root / 'short_junc')
        bv.tool = 'fake'
        bv.WINDOW_SCREEN_THRESHOLD_BYTES = 0

        def short_screen(cmd, **kwargs):
            self.assertEqual(Path(cmd[-2]).read_text().splitlines(), ['>protected', draft])
            return Screen(paf('r0', 'protected', 1200, 0, 1200, cs=False) +
                          paf('r1', 'protected', 1200, 0, 1200, cs=False))

        def short_exact(cmd, stdout, **kwargs):
            if 'asm20' in cmd:
                payload = paf('L', 'draft', 1200, 0, 600) + paf('R', 'draft', 1200, 600, 600)
            else:
                payload = paf('r0', 'protected', 1200, 0, 1200) + paf('r1', 'protected', 1200, 0, 1200)
            stdout.write(payload.encode())

        with patch.object(jr.subprocess, 'Popen', side_effect=short_screen), \
             patch.object(jr.subprocess, 'run', side_effect=short_exact):
            hit, reason = bv(cand, lv, rv, self.root)
        self.assertIsNotNone(hit, reason)
        self.assertEqual(jr.load_plan(hit.evidence)['summary']['gap_length'], 0)

    def test_restored_flank_tandem_seam_relocation_adds_shifted_window(self):
        # Indel inside original L shifts the tandem seam context in protected away from projected_cut.
        rng = random.Random(2026)
        dna = lambda n: ''.join(rng.choices('ACGT', k=n))
        seam_ctx = dna(1000)
        left_orig = dna(5000) + seam_ctx + dna(25000) + 'A' * 15000  # 46 kb
        # Draft deletes 15000 bp inside L's interior (beyond repair window), so projected_cut shifts by +15000.
        left_draft = left_orig[:31000]
        gap = dna(5000)
        right_orig = dna(12000)
        draft = left_draft + gap + right_orig
        cut = 5500  # Center of seam_ctx in draft (5000..6000) and in left_orig (5000..6000); projected_cut is 20500.
        probes = [(i, draft[cut + i : cut + i + 31]) for i in (-3000, 0, 3000)]
        seeds = [('L', 'rightward', self.fa('relocL', left_orig)),
                 ('R', 'leftward', self.fa('relocR', right_orig))]
        lv = Version.capture('L', 1, self.fa('relocLv', draft[:cut]))
        rv = Version.capture('R', 1, self.fa('relocRv', draft[cut - 1000:]))
        cand = Connection('L', 1, 'R', 1, 100., 1000, 0, cut - 1000, cut, 0, 1000, {
            'requires_seam_read_support': True,
            'tandem_cuts': [cut, 1000],
            'seam_probes': probes,
            'certificates': [],
        })
        reads = self.fa('reloc_reads', '>W0\nAAAA\n>W1\nAAAA\n')
        bv = jr.BoundaryVerifier(SimpleNamespace(thread=1, reads_info={'working_hifi': str(reads)}),
                                 seeds, self.root / 'reloc_junc')
        bv.tool = 'fake'
        bv.WINDOW_SCREEN_THRESHOLD_BYTES = 0
        seen_windows = []

        orig_align_window = bv._align_window

        def capture_window(*args, **kwargs):
            seen_windows.append(kwargs.get('windows'))
            return orig_align_window(*args, **kwargs)

        def screen(cmd, **kwargs):
            # Relocated window around 5500 must be the first slice (w0).
            headers = [line[1:] for line in Path(cmd[-2]).read_text().splitlines() if line.startswith('>')]
            self.assertIn('w0', headers)
            return Screen(paf('W0', 'w0', 12000, 2000, 7000, cs=False) +
                          paf('W1', 'w0', 12000, 2000, 7000, cs=False))

        def align(cmd, stdout, **kwargs):
            if 'asm20' in cmd:
                # L aligns with a 15 kb insertion in query (deleted in draft) outside repair window.
                cs_l = ':31000+' + left_orig[31000:]
                l_row = '\t'.join(map(str, [
                    'L', len(left_orig), 0, len(left_orig), '+', 'draft', len(draft),
                    0, len(left_draft), len(left_draft), len(left_draft), 60, 'tp:A:P', 'cs:Z:' + cs_l,
                ])) + '\n'
                r_row = paf('R', 'draft', len(draft), len(left_draft) + len(gap), len(right_orig))
                payload = l_row + r_row
            else:
                protected_len = len(left_orig) + len(gap) + len(right_orig)
                payload = (paf('W0', 'protected', protected_len, 2000, 7000) +
                           paf('W1', 'protected', protected_len, 2000, 7000))
            stdout.write(payload.encode())

        with patch.object(bv, '_align_window', side_effect=capture_window), \
             patch.object(jr.subprocess, 'Popen', side_effect=screen), \
             patch.object(jr.subprocess, 'run', side_effect=align):
            hit, reason = bv(cand, lv, rv, self.root)
        self.assertIsNotNone(hit, reason)
        self.assertEqual(jr.load_plan(hit.evidence)['summary']['tandem_seam']['reads'], ['W0', 'W1'])
        self.assertTrue(any(lo <= 5500 <= hi for lo, hi in seen_windows[0]))

    def test_screen_candidates_shared_ultralong_read_dedup_and_order_independence(self):
        targets = {'w0': ((500, 3000), 0), 'w1': ((10500, 13000), 10000)}
        # 'ul0' and 'ul1' span BOTH w0 and w1 as top hits; w0 and w1 also have unique reads.
        rows = [
            paf('ul0', 'w0', 3500, 500, 2500, cs=False),
            paf('ul1', 'w0', 3500, 500, 2400, cs=False),
            paf('l0', 'w0', 3500, 500, 1800, cs=False),
            paf('l1', 'w0', 3500, 500, 1700, cs=False),
            paf('ul0', 'w1', 3500, 500, 2500, cs=False),
            paf('ul1', 'w1', 3500, 500, 2400, cs=False),
            paf('r0', 'w1', 3500, 500, 1800, cs=False),
            paf('r1', 'w1', 3500, 500, 1700, cs=False),
        ]
        # With limit=4: Round 1 picks ul0 (w0), skips ul0 on w1 and picks ul1 (w1);
        # Round 2 skips ul1 on w0 and picks l0 (w0), then picks r0 (w1). Neither side starved!
        rng = random.Random(42)
        for _ in range(5):
            shuffled = list(rows)
            rng.shuffle(shuffled)
            selected = jr._screen_candidates(shuffled, None, 0, 650, 20, 4, 500, targets=targets)
            self.assertEqual(selected, {'ul0', 'ul1', 'l0', 'r0'})
