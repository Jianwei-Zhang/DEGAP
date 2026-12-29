"""Small synthetic long-tail regressions; no native aligner or assembler required."""
import os
from pathlib import Path
import random
import shlex
import subprocess
import tempfile
from types import SimpleNamespace as NS
import unittest
from unittest.mock import patch

import ResourceLeaseClient as leases
from AutoGapfillerPart3 import JobExecutor, JobManager
from ExtensionFamilies import AttemptResult, Connection, Family, FamilySearch, Version
from FamilyOverlap import MummerOverlap, _possible_forward_seed, joined_sequence, read_sequence
from FamilyRound import SingleRound
from FindExtensionReads import FindExtensionReads
from TandemTail import exact_repeat_growth


class Workspace(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.rng = random.Random(297)

    def dna(self, n):
        return ''.join(self.rng.choices('ACGT', k=n))

    def fasta(self, name, sequence):
        path = self.root / name
        path.write_text('>fixture\n' + sequence + '\n')
        return str(path)

    def overlap(self):
        tools = {name: __file__ for name in ('nucmer', 'delta-filter', 'show-coords')}
        return MummerOverlap(self.root / 'checks', 500, tools=tools)


class OverlapTests(Workspace):
    def test_grid_is_one_sided_at_every_phase(self):
        for offset in range(16):
            seed = self.dna(40)
            self.assertTrue(_possible_forward_seed('A' * offset + seed + 'G' * 50, 'C' + seed.lower()))
        self.assertTrue(_possible_forward_seed('N' * 50, 'A' * 50))

    def compare(self, a, b, span, fast='', validator=None):
        adapter = self.overlap()
        adapter.validator = validator
        left = Version.capture('L', 0, self.fasta('left', a))
        right = Version.capture('R', 0, self.fasta('right', b))
        stages = []

        def stage(directory, name, command, inputs, output, **kwargs):
            if name != 'show-coords':
                return
            clipped = len(read_sequence(directory / 'left.fa')) < len(a)
            stages.append('fast' if clipped else 'full')
            if clipped:
                output.write_text(fast)
            else:
                self.assertGreater(span, 0, 'unnecessary full alignment')
                output.write_text(f'1\t{span}\t{len(a)-span+1}\t{len(a)}\t{span}\t{span}\t100\t'
                                  f'{len(b)}\t{len(a)}\t0\t0\tright\tleft\n')

        with patch.object(adapter, '_stage', side_effect=stage):
            matches = adapter(left, right)
        info = adapter.diagnostic(left, right)
        self.assertEqual([s['stage'] for s in info['stages']], stages)
        if span:
            self.assertEqual(stages, ['fast', 'full'])
            self.assertEqual(joined_sequence(matches[0], left, right), a + b[span:])
        else:
            self.assertEqual((matches, stages), ([], ['fast']))
            self.assertEqual(info['stages'][0]['full_skipped'], 'no_possible_forward_seed')
        return info

    def test_no_forward_seed_skips_empty_and_inverted(self):
        self.compare('A' * 24000, 'C' * 33000, 0)
        info = self.compare('A' * 24000, 'T' * 33000, 0,
                            '1\t100\t100\t1\t100\t100\t100\t20500\t20500\t0\t0\tright\tleft\n')
        self.assertEqual(info['reason'], 'inverted_alignment')

    def test_original_negative_gap_and_disjoint_clips_still_close(self):
        for span in (25000, 36000, 46000):
            common = self.dna(span)
            # Nonterminal, short, then disjoint clips of an exact overlap.
            n = 41000 - span
            fast = (f'{20501-n}\t20500\t1\t{n}\t{n}\t{n}\t100\t20500\t20500\t0\t0\tright\tleft\n'
                    if n > 0 else '')
            info = self.compare(self.dna(7000) + common, common + self.dna(5000), span, fast)
            expected = {25000: 'non_terminal_alignment', 36000: 'overlap_below_minimum', 46000: 'no_alignment'}
            self.assertEqual(info['stages'][0]['reason'], expected[span])

    def test_rejected_clipped_candidate_gets_full_boundary_check(self):
        def verify(candidate, *_):
            if candidate.evidence['stage'] == 'fast':
                return None, 'unproven_original_overlap'
            return candidate, None

        common = self.dna(20500)
        fast = '1\t20500\t1\t20500\t20500\t20500\t100\t20500\t20500\t0\t0\tright\tleft\n'
        info = self.compare(self.dna(3000) + common, common + self.dna(3000), 20500, fast, verify)
        self.assertEqual(info['stages'][0]['reason'], 'unproven_original_overlap')


class SchedulingTests(Workspace):
    def worker(self):
        worker = JobExecutor.__new__(JobExecutor)
        worker.main_output_dir = self.root
        worker.runtime_dir, worker.workers, worker.total_cpu = str(self.root), 4, 16
        return worker

    def test_plans_and_cost_hints_only_change_dispatch_order(self):
        jobs = [dict(job_name=name, job_dir=str(self.root / name), direction='bidirectional',
                     chromosome='chr', gap_id=name, gap_info=dict(gap_len=size, left_len=flank))
                for name, size, flank in [('a', 500, 5), ('b', 100, 1), ('c', 200, 1), ('d', 200, 2)]]
        manager = JobManager.__new__(JobManager)
        manager.degap_params = {'bridge_contigs': 'pool'}
        manager.gap_config, manager.output_dir = {}, self.root
        with patch.object(manager, '_detect_prepared_reads', return_value=False), \
             patch('DirectBridge.batch_plan', return_value={'a'}):
            manager._prepare_job_plans(jobs)
        worker = self.worker()
        worker.job_config, worker.job_list = {'jobs': jobs}, []
        worker._collect_jobs()
        self.assertEqual([row['job']['job_name'] for row in worker.job_list], list('dcba'))
        self.assertEqual([job['job_name'] for job in jobs], list('abcd'))

    def test_lending_memory_ceiling_and_explicit_pin(self):
        worker = self.worker()
        with patch.dict(os.environ, clear=True):
            os.environ.update(worker._worker_env())
            self.assertEqual(leases.assembly_policy(), 'elastic')
            with patch('DirectBridge._available_memory_bytes', return_value=32 << 30):
                for n, expected in [(6, 4), (3, 5), (2, 8), (1, 16)]:
                    worker._publish_remaining(n)
                    self.assertEqual(leases.round_threads(4), expected)
            with patch('DirectBridge._available_memory_bytes', return_value=1 << 30):
                self.assertEqual(leases.round_threads(4), 6)
            with patch('DirectBridge._available_memory_bytes', return_value=0):
                self.assertEqual(leases.round_threads(4), 4)
            self.assertGreater(leases.request('hifiasm', 'test', 8, 16 << 30)['peak_bytes'], 16 << 30)
            os.environ['DEGAP_ELASTIC_HIFIASM'] = '0'
            self.assertEqual(worker._worker_env()['DEGAP_ELASTIC_HIFIASM'], '0')

    def test_assembler_launch_rereads_budget_and_reserves_working_memory(self):
        from GapFillerClass import FindExtensionContigs  # legacy import order
        worker = self.worker()
        source = self.root / 'reads.fa'
        source.write_text('>a\nACGT\n>b\nTGCA\n')

        def fake_run(cmd, **kwargs):
            args = shlex.split(cmd)
            self.assertEqual(args[0], 'hifiasm')
            Path(args[args.index('-o') + 1] + '.p_ctg.gfa').write_text('S\tfixture\tACGT\n')
            return subprocess.CompletedProcess(cmd, 0, '', '')

        with patch.dict(os.environ, clear=True), \
             patch('FindExtensionContigs.shutil.which', return_value='/fixture/hifiasm'), \
             patch('FindExtensionContigs.subprocess.run', side_effect=fake_run):
            os.environ.update(worker._worker_env())
            for i, (remaining, gib, expected) in enumerate([(4, 64, 4), (2, 64, 8), (1, 64, 16), (1, 16, 4)]):
                worker._publish_remaining(remaining)
                obj = FindExtensionContigs.__new__(FindExtensionContigs)
                obj.data_type, obj.strict_tools = 'hifi', True
                elongation = NS(base=NS(thread=4), roundDir=str(self.root / str(i)))
                reads = NS(roundInput=NS(elongation=elongation), extensionReads=str(source))
                obj.extensionReads = reads
                obj.prepareHifiasmReads = lambda: str(source)
                with patch('DirectBridge._available_memory_bytes', return_value=gib << 30), \
                     leases.assembly_headroom(reads):
                    obj.hifiasm()
                argv = obj.assembly_launch['executed_argv']
                self.assertEqual(argv[argv.index('-t') + 1], str(expected))
                self.assertEqual(elongation.base.thread, 4)

    def test_junction_screen_and_exact_bind_at_launch_without_polluting_paf(self):
        from tests.test_degap_grants_and_batch_scan import start_broker
        worker = self.worker()
        worker.total_cpu, worker.workers = 2, 2
        worker._publish_remaining(1)
        mapper = self.root / 'minimap2'
        mapper.write_text('#!/bin/sh\nwhile [ "$1" != "-t" ]; do shift; done\necho "fixture:$2"\n')
        mapper.chmod(0o755)
        seq = self.fasta('fixture.fa', 'ACGT')
        env = patch.dict(os.environ, worker._worker_env())
        env.start()
        self.addCleanup(env.stop)
        os.environ['PATH'] = str(self.root) + ':' + os.environ['PATH']
        os.environ.pop('CGAT_RESOURCE_BROKER', None)
        adapter = self.overlap()
        adapter.configure_boundaries(NS(thread=1), [('L', 'rightward', seq)])
        cmd = [adapter.validator.tool, '-x', 'map-ont', '--secondary=no', '-t', '1', seq, seq]
        self.assertEqual(subprocess.check_output(cmd), b'fixture:2\n')
        server = start_broker(self)
        cmd[3:3] = ['-c', '--cs=long']
        self.assertEqual(subprocess.check_output(cmd), b'fixture:1\n')
        req, = [r for op, r in server.events if op == 'request']
        self.assertEqual((req['stage'], req['desired_cpu']), ('junction-mapping', 2))
        self.assertFalse(server.live)


class RepeatTests(Workspace):
    def search(self, delta, *, new_reads=False, close=False):
        seeds = [('L', 'rightward', self.fasta('l', 'TGC')), ('R', 'leftward', self.fasta('r', 'AGT'))]
        context = {'repeat_loop': True}
        step = SingleRound(NS(allow_terminal_backoff=True), context=context)
        search = FamilySearch(self.root / 'search', seeds, primary='L', context=context, max_rounds=20)

        def extend(family, directory):
            old = read_sequence(family.current.path)
            growth = delta(family)
            text = old + growth if family.key == 'L' else growth + old
            path = self.fasta(directory / 'step.fa', text)
            return AttemptResult(path, (str(family.attempts) if new_reads else 'same',))

        def compare(left, right):
            if close and left.number == right.number == 3:
                return [Connection('L', 3, 'R', 3, 100., 4, 0, left.length-4, left.length, 0, 4)]
            return []

        with patch.object(step, '_call', side_effect=extend):
            return search.run(step, compare)

    def test_same_reads_and_three_exact_steps_stop_both_directions(self):
        search = self.search(lambda _: 'ACGT' * 150)
        self.assertEqual((search.status, search.total_rounds), ('exhausted', 6))
        self.assertEqual(len(search.checked), 16)
        for f in search.families.values():
            self.assertEqual((f.stop_reason, f.current.number), ('tandem_repeat_loop', 3))

    def test_last_repeat_version_still_checked_for_closure(self):
        self.assertEqual(self.search(lambda _: 'ACGT' * 150, close=True).status, 'closed')

    def test_unique_survivor_uses_all_remaining_rounds(self):
        search = self.search(lambda f: self.dna(600) if f.key == 'L' else 'ACGT' * 150)
        self.assertEqual((search.status, search.families['L'].attempts), ('round_limit', 17))

    def test_fresh_molecules_and_a_single_variant_are_not_stagnation(self):
        self.assertFalse(exact_repeat_growth('ACGT' * 449 + 'ACGA', 600))
        self.assertEqual(self.search(lambda _: 'ACGT' * 150, new_reads=True).total_rounds, 20)

    def test_seed_rewrite_is_not_pure_repeat_growth(self):
        versions = [Version.capture('L', i, self.fasta(str(i), 'G' + 'ACGT' * (150*i))) for i in range(3)]
        family = Family('L', 'rightward', versions, last_reads=['same'])
        proposal = AttemptResult(self.fasta('v3', 'C' + 'ACGT' * 450), ('same',))
        step = SingleRound(NS(allow_terminal_backoff=True), context={'repeat_loop': True})
        with patch.object(step, '_call', return_value=proposal):
            self.assertEqual(step(family, self.root), proposal)


class ScanTests(Workspace):
    def test_only_successfully_empty_identical_rough_query_reused(self):
        part = Path(self.fasta('part.fa', 'ACGT'))
        patterns = self.root / 'patterns'
        patterns.write_text('TTTT\n')
        step = SingleRound(NS(thread=1), context={})
        calls = []

        def scan(platform='hifi', fail=False):
            folder = self.root / f'scan-{len(calls)}'
            folder.mkdir(exist_ok=True)
            obj = FindExtensionReads.__new__(FindExtensionReads)
            obj.strict_tools = True
            obj.roundInput = NS(elongation=NS(base=NS(_rough_misses=step._rough_misses)))

            def launch(*args, **kwargs):
                calls.append(platform)
                if fail:
                    raise subprocess.CalledProcessError(1, 'mock')
                (folder / f'temp_{platform}_stage1' / 'part.fa.rough.fa').touch()

            with patch('FindExtensionReads.run_parallel', side_effect=launch), \
                 patch('FindExtensionReads.batched_rough_inputs', return_value=False) as wave:
                result = obj._run_kmer_filter_for_platform('', 'left', [part], platform, str(folder), patterns, [], 1)
                if wave.called:
                    self.assertEqual(wave.call_args.kwargs, {'window': 0.0})
                return result

        budget = self.root / 'budget'
        budget.write_text('8 4 1')
        with patch.dict(os.environ, DEGAP_GAP_BUDGET=str(budget), clear=True):
            with self.assertRaises(subprocess.CalledProcessError):
                scan(fail=True)
            self.assertEqual(scan(), scan())
            self.assertEqual(len(calls), 2)
            scan('ont')
            patterns.write_text('CCCC\n')
            scan()
            st = part.stat()
            part.write_text(part.read_text().replace('ACGT', 'GGGG'))
            os.utime(part, ns=(st.st_atime_ns, st.st_mtime_ns))
            scan()
            self.assertEqual(calls, ['hifi', 'hifi', 'ont', 'hifi', 'hifi'])
