"""Tiny synthetic PAFs and mocked waves; never invoke a mapper or assembler."""
import itertools
import random
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import DirectBridge as db


def hit(name, side, *, gap=0, strand='+', mq=30, span=2000, matches=None,
        qlen=9000, insert=1000, near=False):
    qs = 0 if side == 'L' else 2000 + insert
    ts = (6000 - span if side == 'L' else 0) if near else 1000
    fields = (name, qlen, qs, qs + span, strand, f'w{gap}{side}', 6000, ts,
              ts + span, span if matches is None else matches, span, mq)
    return '\t'.join(map(str, fields)) + '\n'


def pair(name, **kwargs):
    return [hit(name, side, **kwargs) for side in 'LR']


class ScanFixture(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.wings = {gap: ('A' * 6000, 'C' * 6000) for gap in ('a', 'b')}
        self.pool = self.root / 'tiny.fa'
        self.pool.write_text('>read\nACGT\n')
        broker = patch.object(db._BrokerClient, 'from_env', return_value=None)
        broker.start()
        self.addCleanup(broker.stop)


class DualCandidates(ScanFixture):
    def screen(self, rows, platform='ont'):
        self.polish, self.edge, self.mappings = {}, {}, []
        dual = set()

        def wave(jobs, budget, **kwargs):
            self.assertEqual(budget, 3)  # standalone, no thread pool
            for attempt, _, query, out, preset, args in jobs:
                if '.pass1.' in attempt:
                    out.write_text(''.join(rows))
                else:
                    self.assertEqual(query.name, 'dual.fa')
                    names = {s[1:] for s in query.read_text().splitlines() if s.startswith('>')}
                    if dual:
                        self.assertEqual(dual, names)
                    dual.update(names)
                    self.mappings.append((preset, attempt.split('.')[-1]))
                    self.assertIn('--eqx', args)
                    out.touch()

        def extract(_, ids, **kwargs):
            return {name: ('ACGT', i) for i, name in enumerate(sorted(ids))}

        with patch.object(db, '_run_minimap2_wave', wave), patch.object(db, '_extract_fasta_records', extract):
            db.scan(self.pool, self.wings, platform, 500, None, 3, self.root,
                    _polish_candidates=self.polish, _edge_pending=self.edge)
        return dual

    def test_repeat_top_k_per_strand_and_external_exemption(self):
        cap = db.MAX_DUAL_CANDIDATES_PER_GAP_STRAND
        self.assertEqual(cap, 512)
        rows, all_names, expected = [], set(), set()
        for strand in '+-':
            for i in range(2400):  # exceeds intermediate 4*K pruning threshold
                name = f'{strand}{i:04d}'
                all_names.add(name)
                rows.extend(pair(name, strand=strand, mq=60 if i >= 2398 else 20))
                if i < cap - 2 or i >= 2398:
                    expected.add(name)
        self.assertEqual(self.screen(rows), expected)
        self.assertEqual(set(self.polish), expected)
        self.assertEqual(self.mappings, list(itertools.product(('map-ont', 'asm20'), 'LR')))
        random.Random(31).shuffle(rows)
        self.assertEqual(self.screen(rows), expected)
        self.assertEqual(self.screen(reversed(rows), 'hifi'), expected)
        self.assertEqual(self.screen(rows, 'external'), all_names)
        self.assertFalse(self.polish)

    @patch.object(db, 'MAX_DUAL_CANDIDATES_PER_GAP_STRAND', 1)
    def test_no_length_bias_and_best_hit_for_every_locus(self):
        for lengths in ((5000, 500000), (500000, 5000)):
            rows = pair('a', qlen=lengths[0], insert=lengths[0] - 4000)
            rows += pair('b', qlen=lengths[1], insert=lengths[1] - 4000)
            self.assertEqual(self.screen(rows), {'a'})
        # shared loses on gap 0 but wins on gap 1; a weaker later hit must
        # neither hide its best left flank nor count as an extra candidate.
        rows = pair('shared') + pair('shared', gap=1, mq=55) + [hit('shared', 'L', gap=1)]
        rows += pair('other', mq=60) + pair('decoy', gap=1, mq=50)
        for order in (rows, reversed(rows)):
            self.assertEqual(self.screen(order), {'other', 'shared'})

    @patch.object(db, 'MAX_DUAL_CANDIDATES_PER_GAP_STRAND', 1)
    def test_strong_qualifying_and_competing_flanks(self):
        weak = pair('weak', mq=12) + pair('weak', gap=1, mq=12)
        asymmetric = [hit('mixed', 'L', mq=60), hit('mixed', 'R', mq=12),
                      hit('mixed', 'R', gap=1, mq=12)]
        self.assertEqual(self.screen(weak + asymmetric), {'mixed'})
        self.assertEqual(self.screen(asymmetric + pair('strong', mq=5)), {'strong'})
        self.assertEqual(self.screen(pair('a', matches=1800) + pair('z')), {'z'})
        self.assertEqual(self.screen(pair('a') + pair('z', span=2100)), {'z'})
        self.assertFalse(self.screen([hit('x', 'L'), hit('x', 'R', strand='-')]))
        # A higher-MAPQ merely-qualified hit must never overwrite a lower-MAPQ
        # strong (unambiguous) hit on the same (gap, strand, side), in any order.
        strong_vs_qual = [
            hit('keep', 'L', mq=5, span=2000),  # unambiguous at qs=0..2000 -> strong
            hit('keep', 'L', mq=18, span=2000, insert=0).replace('\t0\t2000\t', '\t4000\t6000\t'),
            hit('keep', 'L', gap=1, mq=18, span=2000, insert=0).replace('\t0\t2000\t', '\t4000\t6000\t'),
            hit('keep', 'R', mq=15, span=2000, insert=5000),
            hit('keep', 'R', gap=1, mq=15, span=2000, insert=5000),
        ]
        for order in (strong_vs_qual, list(reversed(strong_vs_qual))):
            self.assertEqual(self.screen(order), {'keep'})

    @patch.object(db, 'MAX_DUAL_CANDIDATES_PER_GAP_STRAND', 1)
    def test_polish_union_without_edge_only_and_additive_one_side(self):
        rows = pair('winner', mq=60) + pair('discarded')
        rows += [hit('hint', 'L', near=True), hit('hor', 'L', span=5000, near=True, qlen=15000)]
        rows += pair('edge', near=True, mq=10, span=3000, insert=2000)
        self.assertEqual(self.screen(rows), {'winner', 'hor'})
        self.assertEqual(set(self.edge['a']), {'edge'})
        self.assertEqual(set(self.polish), {'winner', 'hor', 'hint'})


class ThreadReclamation(ScanFixture):
    def test_mixed_age_wave_budgets_never_exceed_total(self):
        initial = [3, 9, 5, 12]
        for order in itertools.permutations(range(len(initial))):
            pool = db._DynamicThreadPool(initial)
            live = dict(enumerate(initial))
            for idx in order:
                current = {i: pool.current_budget(i) for i in live}
                self.assertEqual(sum(current.values()), sum(initial))
                for i in live:
                    self.assertGreaterEqual(current[i], live[i])
                live = current
                pool.done(idx)
                del live[idx]
                with self.assertRaises(KeyError):
                    pool.current_budget(idx)

    def test_real_scan_next_wave_reclaims_full_share(self):
        other = self.root / 'larger.fa'
        other.write_text('>read\n' + 'A' * 100 + '\n')
        pools = [('hifi', self.pool), ('ont', other)]
        shares = db._weighted_library_threads(pools, 16)
        self.assertLess(shares[0], shares[1])
        started = threading.Barrier(2, timeout=5)
        retired = threading.Event()
        events = {}
        done = db._DynamicThreadPool.done

        def retire(pool, idx):
            done(pool, idx)
            if idx == 0:
                retired.set()

        def wave(jobs, budget, **kwargs):
            if not jobs:
                return
            platform, stage = jobs[0][0].split('.')[1:3]
            events[platform, stage] = budget
            if stage == 'pass1':
                started.wait()
                if platform == 'ont':
                    self.assertTrue(retired.wait(5))
                    jobs[0][3].write_text(''.join(pair('read')))
                    return
            for _, _, _, out, _, _ in jobs:
                out.touch()

        with patch.object(db._DynamicThreadPool, 'done', retire), \
             patch.object(db, '_run_minimap2_wave', wave), patch.object(db, '_rescue_edges', return_value={}) as rescue:
            db.scan_libraries(pools, self.wings, 500, None, 16, self.root)
        self.assertEqual(events, {('hifi', 'pass1'): shares[0], ('ont', 'pass1'): shares[1], ('ont', 'pass2'): 16})
        self.assertEqual(rescue.call_args.args[5], 16)
        self.assertEqual(db._SCRATCH_BUDGET.reserved_bytes(self.root), 0)

    def test_failure_cancels_sibling_and_retires_both(self):
        started = threading.Barrier(2, timeout=5)
        calls = []
        done = db._DynamicThreadPool.done

        def retire(pool, idx):
            done(pool, idx)
            calls.append(idx)

        def scan(path, wings, platform, *args, _cancel, _thread_pool, **kwargs):
            self.assertEqual(_thread_pool(), 4)
            started.wait()
            if platform == 'hifi':
                raise ValueError('fixture failure')
            self.assertTrue(_cancel.wait(5))
            raise db._CancelledError('cancelled sibling')

        with patch.object(db._DynamicThreadPool, 'done', retire), patch.object(db, 'scan', scan):
            with self.assertRaisesRegex(ValueError, 'fixture failure'):
                db.scan_libraries([('hifi', self.pool), ('ont', self.pool)], self.wings, 500, None, 8, self.root)
        self.assertCountEqual(calls, [0, 1])

    def test_hor_and_immediate_edge_rescue_refresh_separately(self):
        left = ''.join(random.Random(9).choices('ACGT', k=6000))
        self.pool.write_text(f'>read\n{left}' + 'T' * 3000 + '\n')
        pool = db._DynamicThreadPool([3, 4, 5])
        seen = []

        def wave(jobs, budget, **kwargs):
            stage = jobs[0][0].split('.')[2]
            seen.append((stage, budget))
            for attempt, _, _, out, _, _ in jobs:
                if stage == 'pass1':
                    out.write_text(''.join(pair('read', near=True, span=3000, insert=4000)))
                elif attempt.endswith('map-ont.L'):
                    row = hit('read', 'L', near=True, mq=60, span=6000)
                    out.write_text(row.rstrip() + '\tcg:Z:6000=\n')
                else:
                    out.touch()
            if stage == 'pass2':
                pool.done(1)
            elif stage == 'pass2b':
                pool.done(2)

        with patch.object(db, '_run_minimap2_wave', wave), patch.object(db, '_rescue_edges') as rescue:
            db.scan(self.pool, {'a': (left, 'C' * 6000)}, 'ont', 500, None, 3, self.root,
                    _thread_pool=lambda: pool.current_budget(0))
        self.assertEqual(seen, [('pass1', 3), ('pass2', 3), ('pass2b', 5)])
        self.assertEqual(rescue.call_args.args[5], 12)

    def test_legacy_signature_and_pools_order(self):
        second = threading.Event()

        def legacy(path, wings, platform, edge, budget, threads, work, *, baseline, alternatives):
            if platform == 'hifi':
                self.assertTrue(second.wait(5))
            else:
                second.set()
            return {'a': [(platform, threads)]}

        with patch.object(db, 'scan', legacy):
            result = db.scan_libraries([('hifi', self.pool), ('ont', self.pool)], self.wings, 500, None, 9, self.root)
        self.assertEqual(result['a'], [('hifi', 4), ('ont', 5)])
