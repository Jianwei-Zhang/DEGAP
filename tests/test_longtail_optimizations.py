"""Small synthetic long-tail regressions; no native aligner or assembler required."""
import os
from pathlib import Path
import random
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import time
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

    def test_junction_nonexecutable_helper_receipt_stability_and_broker_only(self):
        from tests.test_degap_grants_and_batch_scan import start_broker
        worker = self.worker()
        worker.total_cpu, worker.workers = 2, 2
        worker._publish_remaining(1)
        seq = self.fasta('ref.fa', 'ACGT' * 200)
        qry = self.fasta('qry.fa', 'ACGT' * 200)
        mapper = self.root / 'minimap2'
        mapper.write_text(
            '#!/bin/sh\n'
            'printf "fixture\\t800\\t0\\t800\\t+\\tfixture\\t800\\t0\\t800\\t800\\t800\\t60\\ttp:A:P\\tcs:Z::800\\n"\n'
        )
        mapper.chmod(0o755)
        helper_copy = self.root / 'ResourceLeaseClient.py'
        shutil.copyfile(leases.__file__, helper_copy)
        helper_copy.chmod(0o644)  # Lost executable bit after copy/sync.
        self.assertFalse(os.access(helper_copy, os.X_OK))

        work = self.root / 'align_work'
        work.mkdir()
        env_vars = dict(worker._worker_env(), PATH=str(self.root) + ':' + os.environ['PATH'])
        env_vars.pop('CGAT_RESOURCE_BROKER', None)
        outer = patch.dict(os.environ, env_vars, clear=True)
        outer.start()
        self.addCleanup(outer.stop)
        server = start_broker(self)
        adapter = self.overlap()
        adapter.configure_boundaries(NS(thread=1), [('L', 'rightward', seq)])
        adapter.validator.tool = str(helper_copy)
        rows = []
        # _align must run non-executable helper via sys.executable and keep PAF stdout clean.
        paf = adapter.validator._align(work, 'exact', seq, qry, 'asm20',
                                       consume=lambda p: rows.extend(Path(p).read_text().splitlines()))
        self.assertEqual(len(rows), 1)
        self.assertNotIn('[grant]', paf.read_text())
        self.assertIn('[grant]', (work / 'exact.stderr.log').read_text())
        self.assertFalse(server.live)

        # _align_window (screen + exact) must also succeed with non-executable helper.
        adapter.validator.WINDOW_SCREEN_THRESHOLD_BYTES = 1
        win_rows = []
        wpaf = adapter.validator._align_window(work, 'win', seq, qry, 'map-hifi', (0, 800), records=win_rows)
        self.assertEqual(len(win_rows), 1)
        self.assertNotIn('[grant]', wpaf.read_text())
        self.assertIn('[grant]', (work / 'win.screen.stderr.log').read_text())
        self.assertIn('[grant]', (work / 'win.stderr.log').read_text())
        self.assertFalse(server.live)

        # Resuming the exact _align receipt without DEGAP_GAP_BUDGET or broker must match identically.
        broker_env = {k: os.environ[k] for k in ('CGAT_RESOURCE_BROKER', 'CGAT_RESOURCE_TOKEN', 'CGAT_RESOURCE_SCOPE')}
        with patch.dict(os.environ, {'PATH': str(self.root) + ':' + os.environ['PATH']}, clear=True):
            adapter2 = self.overlap()
            adapter2.configure_boundaries(NS(thread=1), [('L', 'rightward', seq)])
            self.assertEqual(adapter2.validator.tool, str(mapper))
            reused = []
            adapter2.validator._align(work, 'exact', seq, qry, 'asm20',
                                      consume=lambda p: reused.extend(Path(p).read_text().splitlines()))
            self.assertEqual(reused, rows)

            # Broker-only (without DEGAP_GAP_BUDGET) must still wrap through ResourceLeaseClient.
            os.environ.update(broker_env)
            before_events = len(server.events)
            adapter3 = self.overlap()
            adapter3.configure_boundaries(NS(thread=1), [('L', 'rightward', seq)])
            self.assertEqual(adapter3.validator.tool, str(Path(leases.__file__).resolve()))
            work3 = self.root / 'broker_only'
            work3.mkdir()
            adapter3.validator._align(work3, 'exact', seq, qry, 'asm20')
            new_reqs = [r for op, r in server.events[before_events:] if op == 'request']
            self.assertEqual(len(new_reqs), 1)
            self.assertEqual((new_reqs[0]['stage'], new_reqs[0]['desired_cpu']), ('junction-mapping', 1))
            self.assertFalse(server.live)

    def test_junction_mapper_sigterm_drains_child_and_releases_broker_lease(self):
        from tests.test_degap_grants_and_batch_scan import start_broker
        worker = self.worker()
        worker.total_cpu, worker.workers = 2, 2
        worker._publish_remaining(1)
        started = self.root / 'child.pid'
        mapper = self.root / 'minimap2'
        mapper.write_text(f'#!/bin/sh\necho $$ > {shlex.quote(str(started))}\nexec sleep 30\n')
        mapper.chmod(0o755)
        seq = self.fasta('sig.fa', 'ACGT')
        env_vars = dict(worker._worker_env(), PATH=str(self.root) + ':' + os.environ['PATH'])
        outer = patch.dict(os.environ, env_vars, clear=True)
        outer.start()
        self.addCleanup(outer.stop)
        server = start_broker(self)
        proc = subprocess.Popen(
            [sys.executable, str(Path(leases.__file__).resolve()), '-x', 'map-ont', '-t', '1', seq, seq],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        try:
            deadline = time.monotonic() + 10
            while not started.is_file() or not started.read_text().strip():
                self.assertLess(time.monotonic(), deadline, 'fake minimap2 never started')
                time.sleep(0.02)
            child_pid = int(started.read_text().strip())
            proc.send_signal(signal.SIGTERM)
            out, err = proc.communicate(timeout=10)
        finally:
            if proc.poll() is None:
                proc.kill()
                proc.wait(timeout=5)
        self.assertEqual(proc.returncode, 128 + signal.SIGTERM)
        self.assertEqual(out, b'')
        self.assertIn(b'[grant]', err)
        self.assertFalse(server.live)
        with self.assertRaises(ProcessLookupError):
            os.kill(child_pid, 0)

    def test_round_threads_respects_reclaimable_cgroup_page_cache(self):
        worker = self.worker()
        worker._publish_remaining(1)
        gib = 1 << 30
        cg_root = self.root / 'cgroup'
        cg_job = cg_root / 'job'
        cg_job.mkdir(parents=True)
        (cg_job / 'memory.max').write_text(f'{32 * gib}\n')
        # 30 GiB current usage, of which 26 GiB is clean unmapped inactive_file cache.
        (cg_job / 'memory.current').write_text(f'{30 * gib}\n')
        (cg_job / 'memory.stat').write_text(
            f'anon {3 * gib}\n'
            f'inactive_file {26 * gib}\n'
            f'active_file {1 * gib}\n'
            f'file_mapped {1 * gib}\n'
            f'file_dirty 0\n'
            f'file_writeback 0\n'
            f'shmem {1 * gib}\n'
        )
        meminfo = self.root / 'meminfo'
        meminfo.write_text(f'MemTotal: {64 * 1024 * 1024} kB\nMemAvailable: {60 * 1024 * 1024} kB\n')
        proc_cg = self.root / 'self_cgroup'
        proc_cg.write_text('0::/job\n')

        real_path = Path

        def fake_path(p, *args):
            s = str(p)
            if s == '/proc/meminfo':
                return real_path(meminfo)
            if s == '/proc/self/cgroup':
                return real_path(proc_cg)
            if s == '/sys/fs/cgroup':
                return real_path(cg_root, *args)
            return real_path(p, *args)

        with patch.dict(os.environ, worker._worker_env(), clear=True), \
             patch('DirectBridge.Path', side_effect=fake_path):
            # Reclaimable file cache restores ~28 GiB headroom -> full lending (16 threads).
            self.assertEqual(leases.round_threads(4), 16)
            # If the same 30 GiB is anonymous/mapped/dirty/shmem (non-reclaimable), headroom is 2 GiB -> bounded to 8.
            (cg_job / 'memory.stat').write_text(
                f'anon {20 * gib}\n'
                f'inactive_file {5 * gib}\n'
                f'active_file {5 * gib}\n'
                f'file_mapped {6 * gib}\n'
                f'file_dirty {2 * gib}\n'
                f'file_writeback {2 * gib}\n'
                f'shmem {4 * gib}\n'
            )
            self.assertEqual(leases.round_threads(4), 8)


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
