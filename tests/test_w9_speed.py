"""Tiny local fixtures. No native assembly or mapping in these tests."""
import multiprocessing
import os
from pathlib import Path
import random
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import DirectBridge as db
import ExtensionFamilies as ef
from FamilyResult import load_result, publish_search
from FamilyRound import SingleRound
import ResourceLeaseClient as leases


class PairedSearch(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        env = patch.dict(os.environ)
        env.start()
        self.addCleanup(env.stop)
        for name in ('DEGAP_ASSEMBLY_RUNTIME', 'DEGAP_GAP_BUDGET', 'DEGAP_ELASTIC_HIFIASM',
                     'CGAT_RESOURCE_BROKER'):
            os.environ.pop(name, None)
        self.seeds = []
        for key, direction, seq in [('L', 'rightward', 'AAAA'), ('R', 'leftward', 'GGGG')]:
            path = self.root / (key + '.fa')
            path.write_text(f'>{key}\n{seq}\n')
            self.seeds.append((key, direction, path))
        self.adapter = SingleRound(SimpleNamespace(thread=9, ont_quality_sources=[]), context={})
        self.adapter._call = self.grow
        self.pairs = []

    def search(self, rounds=2, limit=None, name='gap'):
        return ef.FamilySearch(self.root / name, self.seeds, primary='L', context={},
                               max_rounds=rounds, max_length=limit)

    def compare(self, a, b):
        key = a.number, b.number
        self.assertNotIn(key, self.pairs)
        self.pairs.append(key)
        return []

    def grow(self, family, directory):
        path = directory / 'proposal.fa'
        old = Path(family.current.path).read_text().splitlines()[1]
        seq = old + 'CCCC' if family.key == 'L' else 'CCCC' + old
        path.write_text(f'>{family.key}\n{seq}\n')
        return ef.AttemptResult(str(path), (family.key + str(family.attempts),))

    def run_pair(self, search, compare=None):
        return search.run(self.adapter, compare or self.compare, parallel_sides=self.adapter.parallel_sides)

    def test_real_overlap_isolated_side_state_canonical_receipts_odd_budget_and_pairs(self):
        barrier = multiprocessing.get_context('fork').Barrier(2, timeout=6)
        def work(family, directory):
            base = self.adapter._elongation(family, directory / 'reads').base
            if family.attempts == 1:
                self.assertEqual((base.thread, leases.round_threads(100)), (4, 4))
                self.assertEqual(directory.parts[-3:], ('attempts', '0' if family.key == 'L' else '1', '1'))
                self.assertFalse(base._rough_misses)
                base._rough_misses['key'] = family.key
                base.ont_quality_sources.append(family.key)
                with leases.standalone_assembly(1, 4) as fds:
                    self.assertTrue(fds)
                    (directory / 'gate').write_text(os.environ['DEGAP_ASSEMBLY_RUNTIME'])
                    barrier.wait()
                    self.assertEqual(base._rough_misses['key'], family.key)
                    self.assertEqual(base.ont_quality_sources, [family.key])
                    if family.key == 'L':
                        time.sleep(.06)
            else:
                self.assertEqual(base.thread, 9)
                self.assertEqual(family.used_reads, ['L1'])
            return self.grow(family, directory)
        self.adapter._call = work
        with patch.object(db, '_available_memory_bytes', return_value=32 << 30):
            s = self.run_pair(self.search(3))
        gates = [p.read_text() for p in s.directory.glob('attempts/*/1/gate')]
        self.assertEqual((len(gates), len(set(gates))), (2, 1))
        self.assertEqual((self.adapter.base.thread, self.adapter._rough_misses,
                          self.adapter.base.ont_quality_sources), (9, {}, []))
        self.assertNotIn('DEGAP_ASSEMBLY_RUNTIME', os.environ)
        self.assertEqual((s.total_rounds, s.completed_attempts, s.status), (3, 3, 'round_limit'))
        self.assertEqual(self.pairs, [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1)])
        self.assertEqual(len(s.checked), 6)
        self.assertEqual([t['pairs'] for t in s.timings if 'pairs' in t], [1, 3, 2])
        rounds = [t for t in s.timings if t['kind'] == 'round']
        self.assertEqual([(t['family'], t['round_index']) for t in rounds], [('L', 1), ('R', 2), ('L', 3)])
        self.assertGreater(rounds[0]['attempt_elapsed_s'], rounds[1]['attempt_elapsed_s'])
        self.assertEqual(s.families['L'].used_reads, ['L1', 'L2'])
        self.assertEqual(s.families['R'].used_reads, ['R1'])
        self.run_pair(self.search(3))  # no re-checks

    def test_closure_and_published_report_with_paired_histories(self):
        def close(a, b):
            self.compare(a, b)
            return [ef.Connection('L', 1, 'R', 1, 100, 4, 0, 4, 8, 0, 4)] if a.number and b.number else []
        s = self.run_pair(self.search(None), close)
        self.assertEqual((s.status, s.completed_attempts, len(s.checked)), ('closed', 2, 4))
        result = publish_search(s)
        self.assertEqual(load_result(s.directory), result)
        self.assertIn('AAAACCCCGGGG', (s.directory / result['final_sequence']).read_text())
        self.assertTrue((s.directory / 'family-report.html').is_file())
        self.assertEqual([u['family'] for u in result['runtime']['units'] if u['kind'] == 'round'], ['L', 'R'])

    def test_partial_batch_recovers_only_unfinished_side_even_when_grant_shrinks(self):
        def fail_left(family, directory):
            if family.key == 'L':
                raise RuntimeError('interrupted')
            return self.grow(family, directory)
        self.adapter._call = fail_left
        with self.assertRaisesRegex(RuntimeError, 'interrupted'):
            self.run_pair(self.search())
        s = self.search()
        self.assertEqual([i['family'] for i in s.pending], ['L', 'R'])
        self.assertEqual((s.total_rounds, s.completed_attempts), (2, 0))
        self.assertTrue((s.directory / 'attempts/1/1/result.json').exists())
        def resume(family, directory):
            self.assertEqual(family.key, 'L')
            return self.grow(family, directory)
        self.adapter.base.thread = 2
        self.adapter._call = resume
        self.run_pair(s)
        self.assertEqual((s.completed_attempts, s.total_length, len(self.pairs)), (2, 8, 4))

    def test_precommit_interrupt_reuses_both_and_rejects_invalid_pending(self):
        original = ef.atomic_json
        def crash(path, value):
            if path.name == 'families.json' and value['completed_attempts'] == 2:
                raise OSError('precommit')
            original(path, value)
        s = self.search()
        with patch.object(ef, 'atomic_json', crash), self.assertRaisesRegex(OSError, 'precommit'):
            self.run_pair(s)
        checkpoint = ef.read_json(s.checkpoint)
        checkpoint['pending'].reverse()
        original(s.checkpoint, checkpoint)
        with self.assertRaisesRegex(ValueError, 'pending batch'):
            self.search()
        checkpoint['pending'].reverse()
        original(s.checkpoint, checkpoint)
        self.adapter._call = lambda *_: self.fail('completed side repeated')
        s = self.run_pair(self.search())
        self.assertEqual((s.total_rounds, s.total_length), (2, 8))

    def test_legacy_pending_cursor_one_round_and_length_boundaries(self):
        with self.assertRaisesRegex(RuntimeError, 'legacy'):
            self.search().run(lambda *_: (_ for _ in ()).throw(RuntimeError('legacy')), self.compare)
        s = self.search()
        self.assertIsInstance(s.pending, dict)
        self.assertEqual(s.cursor, 1)
        s.run(self.grow, self.compare, parallel_sides=lambda: self.fail('must resume in schedule order'))
        self.assertEqual([u['pairs'] for u in s.timings if 'pairs' in u], [1, 1, 2])
        for n, length, expected in [(1, None, 1), (2, 0, 0)]:
            s = self.search(n, length, f'serial{n}')
            s.run(self.grow, lambda *_: [], parallel_sides=lambda: self.fail('no headroom'))
            self.assertEqual(s.completed_attempts, expected)
        s = self.run_pair(self.search(4, 3, 'bounded'), lambda *_: [])
        self.assertEqual((s.status, s.total_length, s.families['R'].current.number), ('length_limit', 4, 0))

    def test_stopped_side_and_direct_closure(self):
        s = self.search()
        s.run(self.grow, lambda *_: [ef.Connection('L', 0, 'R', 0, 100, 4, 0, 0, 4, 0, 4)],
              parallel_sides=lambda: self.fail('no extension before direct check'))
        self.assertEqual(s.total_rounds, 0)
        self.adapter._call = lambda f, d: ef.AttemptResult(stop_reason='stop') if f.key == 'L' else self.grow(f, d)
        s = self.run_pair(self.search(4, name='stop'))
        self.assertEqual([f.attempts for f in s.families.values()], [1, 3])

    def test_tail_lending_memory_clamp_broker_and_legacy_handle(self):
        self.assertIsNone(leases.parallel_side_threads(3))
        self.assertEqual(leases.parallel_side_threads(8), 4)
        self.adapter.base.readsDict = object()
        self.assertIsNone(self.adapter.parallel_sides())
        budget = self.root / 'budget'
        os.environ['DEGAP_GAP_BUDGET'] = str(budget)
        budget.write_text('32 4 7')
        self.assertIsNone(leases.parallel_side_threads(8))
        budget.write_text('48 4 4')
        self.assertEqual(leases.parallel_side_threads(12), 6)
        budget.write_text('32 8 2')
        with patch.object(db, '_available_memory_bytes', return_value=0):
            self.assertIsNone(leases.parallel_side_threads(4))
        with patch.object(db, '_available_memory_bytes', return_value=64 << 30):
            self.assertEqual(leases.parallel_side_threads(4), 8)
            os.environ['DEGAP_ASSEMBLY_RUNTIME'] = str(self.root)
            with leases.side_budget(8, 'do-not-replace'):
                self.assertEqual(os.environ['DEGAP_ASSEMBLY_RUNTIME'], str(self.root))
                self.assertEqual(leases.round_threads(100), 8)
                budget.write_text('32 8 1')
                self.assertEqual(leases.round_threads(100), 8)
                req = leases.request('hifiasm', 'side', 8, 100)
                self.assertEqual(req['peak_bytes'], 100 + 6 * leases._EXTRA_THREAD_BYTES)
                with patch.object(db, '_available_memory_bytes', return_value=0):
                    self.assertEqual(leases.round_threads(8), 2)
        os.environ['CGAT_RESOURCE_BROKER'] = '/broker'
        with leases.side_budget(4, 'private'), leases.standalone_assembly(100, 4) as fds:
            self.assertEqual(fds, ())  # broker remains the sole RAM authority


class Polish(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        rng = random.Random(913)
        self.drafts = {g: ''.join(rng.choices('ACGT', k=2000)) for g in 'abc'}
        self.pools = [('hifi', self.root / 'hifi.fa'), ('ont', self.root / 'ont.fa')]
        for _, path in self.pools:
            path.write_text('>test\nACGT\n')

    def test_ranked_repeat_pileup_bounded_before_retention_and_active_only_fasta(self):
        rows = []
        for g in range(2):
            for i in range(2200):
                for side, start in [('L', 0), ('R', 3000)]:
                    fields = (f'g{g}_{i:04}', 9000, start, start + 2000, '+', f'w{g}{side}',
                              6000, 1000, 3000, 2000, 2000, 60 if i == 2199 else 30)
                    rows.append('\t'.join(map(str, fields)) + '\n')
        expected = {f'g0_{i:04}' for i in range(255)} | {'g0_2199'}
        queries = []
        def wave(jobs, threads, **kwargs):
            for stage, ref, query, paf, *_ in jobs:
                if '.pass1.' in stage:
                    paf.write_text(''.join(rows))
                else:
                    if 'polish_cand' in stage:
                        queries.append([line[1:] for line in query.read_text().splitlines() if line.startswith('>')])
                    else:
                        self.assertEqual(query.name, 'dual.fa')
                        self.assertEqual(query.read_text().count('>'), 1024)  # bridge cap unaffected
                    paf.touch()
        def extract(pool, ids, **kwargs):
            return {rid: ('ACGT', i) for i, rid in enumerate(sorted(ids))}
        with patch.object(db, '_run_minimap2_wave', wave), patch.object(db, '_extract_fasta_records', extract), \
                patch.object(db, 'MIN_POLISH_RECRUIT_READS', 0):
            for _ in range(2):
                pools = {}
                db.scan_libraries(self.pools[:1], {g: ('A' * 6000, 'C' * 6000) for g in 'ab'},
                                  500, None, 1, self.root, _polish_candidates=pools)
                self.assertEqual([len(pools['hifi'][g]) for g in 'ab'], [256, 256])
                db._recruit_polishing_pointers(self.pools[:1], {'a': self.drafts['a']}, {}, 1,
                                               self.root, candidate_pools=pools)
                rows.reverse()
        self.assertEqual(queries[0], queries[1])
        self.assertEqual(set(queries[0]), expected)
        self.assertEqual(len(queries[0]), 256)

    @staticmethod
    def hits(key, prefix, end=2000):
        return ''.join(f'{prefix}{i}\t2000\t0\t{end}\t+\t{key}\t2000\t0\t{end}\t{end}\t{end}\t60\n'
                       for i in range(30))

    def test_residual_only_reference_and_hifi_coverage_gate(self):
        hits = self.hits
        observed = []
        def wave(jobs, threads, **kwargs):
            for stage, ref, query, paf, *_ in jobs:
                targets = [line for line in ref.read_text().splitlines() if line.startswith('>')]
                observed.append((stage, targets))
                if 'polish_cand' in stage:
                    paf.write_text(hits('b0', 'a'))
                elif stage.endswith('.hifi'):
                    paf.write_text(hits('b1', 'b') + hits('b2', 'c', 500))
                else:
                    paf.write_text(hits('b2', 'o'))
        def extract(_, ids, **kwargs):
            return {rid: ('ACGT', 100) for rid in ids}
        candidates = {'hifi': {f'a{i}': ('ACGT', i) for i in range(30)}}
        with patch.object(db, '_run_minimap2_wave', wave), patch.object(db, '_extract_fasta_records', extract):
            result = db._recruit_polishing_pointers(self.pools[::-1], self.drafts, {}, 4, self.root,
                                                    candidate_pools=candidates)
        self.assertEqual(observed, [('directbridge.polish_cand.hifi', ['>b0', '>b1', '>b2']),
                                    ('directbridge.polish_recruit.hifi', ['>b1', '>b2']),
                                    ('directbridge.polish_recruit.ont', ['>b2'])])
        self.assertEqual([len(result[g]) for g in 'abc'], [30, 30, 60])
        self.assertEqual({p['platform'] for p in result['b']}, {'hifi'})
        self.assertEqual({p['platform'] for p in result['c']}, {'hifi', 'ont'})

    def test_sufficient_hifi_skips_ont_and_matches_normal_candidate_pointers(self):
        records = {f'a{i}': ('ACGT', i) for i in range(30)}
        pool = db._PolishPool()
        pool.add('a', ((rid, (1,), record) for rid, record in records.items()))
        stages = []
        def wave(jobs, threads, **kwargs):
            for stage, ref, query, paf, *_ in jobs:
                stages.append(stage)
                paf.write_text(self.hits('b0', 'a'))
        with patch.object(db, '_run_minimap2_wave', wave), patch.object(db, '_extract_fasta_records', return_value=records):
            results = [db._recruit_polishing_pointers(self.pools, {'a': self.drafts['a']}, {}, 2, self.root,
                                                      candidate_pools=candidates)
                       for candidates in ({'hifi': records}, {'hifi': pool}, None)]
        self.assertEqual(results[0], results[1])
        self.assertEqual(results[0], results[2])
        self.assertEqual(len(results[0]['a']), 30)
        self.assertEqual(stages, ['directbridge.polish_cand.hifi'] * 2 + ['directbridge.polish_recruit.hifi'])
