"""Small synthetic overlaps, original boundary projections and seam witnesses."""
import gzip
import json
from pathlib import Path
import random
import shutil
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import DirectBridge as db
from ExtensionFamilies import Connection, Version
from FamilyOverlap import MummerOverlap, joined_sequence, parse_coords
from JunctionRepair import BoundaryVerifier, load_plan


class ConsensusTests(unittest.TestCase):
    def assess(self, n, positives, mapqs=(60, 60)):
        group = [dict(molecule_id=str(i), length=-8300, anchors=[dict(mapq=q) for q in mapqs])
                 for i in range(n)]
        return db.assess_negative_overlap_conflict(group[0], group, [dict(lengths=c) for c in positives])

    def test_dispersed_singletons_and_contested_negatives(self):
        outliers = [[100 * 2**i] for i in range(12)]
        for n in (3, 4, 5, 12):
            result = self.assess(90, outliers[:n])
            self.assertEqual(result['decision'], 'pass')
            self.assertEqual(result['positive_voters'], n)
            # Existing severe dispersion policy requires at least 12 voters.
            self.assertEqual(result['severe_dispersion'], n >= 12)
        for n in (2, 3, 4):
            for positives in (outliers[:n], outliers[:3], outliers[:5], [[500] * (n + 1)]):
                self.assertEqual(self.assess(n, positives)['decision'], 'diagnostic_only')

    def test_genuine_severe_dispersion_needs_threefold_and_same_read_dual_mapq(self):
        positives = [[100 * 2**i] for i in range(12)]
        self.assertEqual(self.assess(36, positives, (50, 50))['decision'], 'pass')
        self.assertEqual(self.assess(35, positives)['decision'], 'diagnostic_only')
        for mq in ((49, 60), (60, 49), (60, 255), (255, 255), (None, 60), (True, 60), (60,)):
            self.assertEqual(self.assess(90, positives, mq)['decision'], 'diagnostic_only')
        # Strong anchors split across two different molecules must not qualify.
        split_group = (
            [dict(molecule_id=f'a{i}', length=-8300, anchors=[dict(mapq=60), dict(mapq=20)]) for i in range(45)]
            + [dict(molecule_id=f'b{i}', length=-8300, anchors=[dict(mapq=20), dict(mapq=60)]) for i in range(45)]
        )
        res = db.assess_negative_overlap_conflict(
            split_group[0], split_group, [dict(lengths=c) for c in positives]
        )
        self.assertEqual(res['decision'], 'diagnostic_only')
        # Boundary winner_votes 4 vs 5 against 3 positive singletons.
        self.assertEqual(self.assess(4, positives[:3])['decision'], 'diagnostic_only')
        self.assertEqual(self.assess(5, positives[:3])['decision'], 'pass')


class Fixture(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.rng = random.Random(7019)

    def dna(self, n):
        return ''.join(self.rng.choices('ACGT', k=n))

    @staticmethod
    def mutate(seq, step):
        change = str.maketrans('ACGT', 'CGTA')
        return ''.join(base.translate(change) if i % step == step // 2 else base
                       for i, base in enumerate(seq))

    def fa(self, name, seq):
        path = self.root / (name + '.fa')
        path.write_text(f'>{name}\n{seq}\n')
        return path


class OverlapProofTests(Fixture):
    def test_low_copy_chain_is_forward_and_bounded(self):
        # Every 21-mer occurs at least twice, including across copy boundaries.
        block = self.dna(2600)
        a = block * 3
        b = self.mutate(block, 100) * 3
        self.assertTrue(db.homologous_overlap(a, b))
        self.assertTrue(db.verified_original_overlap('TT' + a, b + 'GG', len(b), len(a)))
        self.assertTrue(db.homologous_overlap(a, b[:4000] + 'G' + b[4000:]))
        for other in (self.mutate(block, 14) * 3, db.rc(b), self.dna(len(a)),
                      b[500:], b[:300] + 'N' + b[301:]):
            self.assertFalse(db.homologous_overlap(a, other))
        for seq in (self.dna(600) * 3, self.dna(177) * 40, 'AC' * 4000):
            self.assertFalse(db.homologous_overlap(seq, self.mutate(seq, 100)))

    def test_tip_divergence_scales_only_on_long_overlaps(self):
        seq = self.dna(13800)
        for other in ('T' * 150 + seq[150:], seq[:-150] + 'T' * 150):
            self.assertTrue(db.homologous_overlap(seq, other))
        self.assertFalse(db.homologous_overlap(seq[:1500], 'T' * 100 + seq[100:1500]))
        self.assertFalse(db.homologous_overlap(seq[:499], seq[:499]))
        self.assertFalse(db.verified_original_overlap(seq[:499], self.mutate(seq[:499], 50), 499))

    def test_cgat_parity_end_clip_ratio_fallback_types_and_25kb_perf(self):
        import time

        # 5% length ratio enforced on unique-anchor overlaps (matches CGAT _overlap_lengths_ok).
        uniq = self.dna(1000)
        self.assertFalse(db.homologous_overlap(uniq, uniq + self.dna(100)))
        self.assertFalse(db.homologous_overlap(uniq[:500], uniq[:500] + self.dna(50)))

        # Low-copy branch enforces max_end_clip (<=500 bp) on both ends.
        rep_unit = self.dna(6500)
        rep3 = rep_unit * 3  # 19,500 bp, every 21-mer has multiplicity 3
        self.assertTrue(db.homologous_overlap(rep3, self.mutate(rep3, 100)))
        self.assertFalse(db.homologous_overlap(
            self.dna(700) + rep3, self.dna(700) + self.mutate(rep3, 100)
        ))
        self.assertFalse(db.homologous_overlap(
            rep3 + self.dna(700), self.mutate(rep3, 100) + self.dna(700)
        ))

        # Low-copy fallback triggers even when >=8 unique k-mers exist in one small edge.
        edge_uniq = self.dna(120)
        a_mixed = edge_uniq + rep_unit[:2600] * 3
        b_mixed = edge_uniq + self.mutate(rep_unit[:2600], 100) * 3
        self.assertTrue(db.homologous_overlap(a_mixed, b_mixed))

        # verified_original_overlap rejects invalid/mismatched left_overlap even on exact trim match.
        shared = self.dna(600)
        left_exact = self.dna(500) + shared
        right_exact = shared + self.dna(500)
        self.assertTrue(db.verified_original_overlap(left_exact, right_exact, 600))
        self.assertTrue(db.verified_original_overlap(left_exact, right_exact, 600, 600))
        for bad_trim in (False, True, 0, -5, 600.0, len(right_exact) + 1):
            self.assertFalse(db.verified_original_overlap(left_exact, right_exact, bad_trim))
        for bad_lov in (False, True, 0, -5, 600.0, len(left_exact) + 1, 50):
            self.assertFalse(db.verified_original_overlap(left_exact, right_exact, 600, bad_lov))

        # 25 kb repeat-rich overlap (every 21-mer multiplicity 4 within 5% band) runs in O(N log N).
        blocks = [self.dna(300) * 4 for _ in range(21)]  # 25,200 bp, 4 local copies per block
        big_a = ''.join(blocks)
        big_b = self.mutate(big_a, 100)
        t0 = time.monotonic()
        self.assertTrue(db.homologous_overlap(big_a, big_b))
        self.assertLess(time.monotonic() - t0, 3.0)

    @unittest.skipUnless(shutil.which('minimap2'), 'tiny native mapping required')
    def test_external_low_copy_scan_and_checked_replay(self):
        shared = self.dna(2600) * 3
        prefix, suffix = self.dna(6000), self.dna(6000)
        wings = prefix + shared, self.mutate(shared, 100) + suffix
        pool = self.fa('donor', prefix + shared + suffix)
        found = db.scan(pool, {'g': wings}, 'external', 500, 50000, 1, self.root, parallel=False)
        plan = dict(schema='degap-external-bridge-plan-v2', pool=str(pool),
                    wings=list(map(db.sha, wings)), winner=db.external_winners(found)['g'])
        candidate, _ = db.plan_winner(plan, wings, 500, 50000)
        self.assertEqual((candidate['length'], candidate['left_overlap'], candidate['right_trim']),
                         (-7800, 7800, 7800))
        candidate['left_overlap'] += 1
        with self.assertRaisesRegex(ValueError, 'Unverified negative-gap'):
            db.plan_winner(plan, wings, 500, 50000)

    def test_read_plan_proof_uses_originals_not_cropped_windows(self):
        shared = self.dna(6500)
        left, right = self.dna(4000) + shared, shared + self.dna(4000)
        wings = left[-4000:], right[:4000]
        read = left + right[6500:]
        prepared = self.root / 'processed_reads'
        prepared.mkdir()
        pool = prepared / 'ont_reads.fa'
        pool.write_text(f'>read\n{read}\n')
        row = dict(id='read', platform='ont', strand='+', start=4000, end=10500, length=-6500,
                   left_overlap=6500, right_trim=6500, record_offset=0, sha256=db.sha(shared),
                   molecule_sha256=db.sha(read), molecule_length=len(read),
                   anchors=[dict(bp=4000, identity=.99, mapq=60, clip=0)] * 2)
        path = self.root / 'read-bridge-plan.json'
        path.write_text(json.dumps(dict(schema='degap-read-bridge-plan-v2', wings=list(map(db.sha, wings)),
                                        pools={'ont': db._pool_binding(pool)}, candidates=[row])))
        base = SimpleNamespace(out=self.root, seqleft=self.fa('L', left), seqright=self.fa('R', right),
                               thread=1, edge=500, read_bridge_plan=path)
        search = SimpleNamespace(winner=None, status='exhausted', max_length=50000, families={})
        candidate, _ = db.read_bridge(search, base, wings)
        self.assertEqual(candidate['left_overlap'], 6500)

    def test_both_original_cuts_are_projected_through_indel(self):
        shared = self.dna(8650)
        left_seq = self.dna(4000) + shared[:4000] + 'G' + shared[4000:]
        right_seq = shared + self.dna(4000)
        left = Version.capture('L', 0, self.fa('L', left_seq))
        right = Version.capture('R', 0, self.fa('R', right_seq))
        verifier = BoundaryVerifier(SimpleNamespace(thread=1), [('L', 'rightward', left.path),
                                    ('R', 'leftward', right.path)], self.root / 'junctions')
        candidate = Connection('L', 0, 'R', 0, 99.98, 8650, 0, 4000, len(left_seq), 0, 8650)
        paf = self.root / 'boundaries.paf'
        paf.write_text('L\t12651\t0\t12651\t+\tdraft\t16651\t0\t12651\t12651\t12651\t60\tcs:Z::12651\n'
                       'R\t12650\t0\t12650\t+\tdraft\t16651\t4000\t16651\t12650\t12651\t60\tcs:Z::4000-g:8650\n')
        with patch.object(verifier, '_align', side_effect=lambda *a, consume: consume(paf)), \
             patch.object(db, 'verified_original_overlap', wraps=db.verified_original_overlap) as verify:
            hit, reason = verifier(candidate, left, right, self.root)
            self.assertIsNotNone(hit, reason)
            verify.assert_called_once_with(left_seq, right_seq, 8650, left_overlap=8651)
        summary = load_plan(hit.evidence)['summary']
        self.assertEqual((summary['left_overlap'], summary['overlap_trim']), (8651, 8650))
        self.assertEqual(joined_sequence(hit, left, right), left_seq + right_seq[8650:])
        # Out-of-range right_cut (outside anchors["L"]) must fail closed.
        paf_bad = self.root / 'boundaries_bad.paf'
        paf_bad.write_text('L\t12651\t0\t12651\t+\tdraft\t16651\t4000\t16651\t12651\t12651\t60\tcs:Z::12651\n'
                           'R\t12650\t0\t12650\t+\tdraft\t16651\t3000\t15650\t12650\t12650\t60\tcs:Z::12650\n')
        verifier_bad = BoundaryVerifier(SimpleNamespace(thread=1), [('L', 'rightward', left.path),
                                        ('R', 'leftward', right.path)], self.root / 'junctions-bad')
        with patch.object(verifier_bad, '_align', side_effect=lambda *a, consume: consume(paf_bad)):
            hit_bad, reason_bad = verifier_bad(candidate, left, right, self.root)
            self.assertIsNone(hit_bad)
            self.assertEqual(reason_bad, 'unresolved_original_overlap_cut')


class CandidateTests(Fixture):
    def parse(self, size, identity, lclip=0, rclip=0, *, reads=True, reverse=False):
        left = Version('L', 1, 'unused', '', 40000)
        right = Version('R', 1, 'unused', '', 40000)
        start, end = left.length - lclip - size + 1, left.length - lclip
        if reverse:
            start, end = end, start
        path = self.root / 'coords'
        row = [rclip + 1, rclip + size, start, end, size, size, identity, 40000, 40000, 0, 0, 'right', 'left']
        path.write_text('\t'.join(map(str, row)) + '\n')
        return parse_coords(path, left, right, left_offset=0, left_tail_length=40000,
                            right_tail_length=40000, edge=500, allow_read_rescue=reads)

    def test_independent_votes_use_original_molecule_ids(self):
        prepared = self.root / 'processed_reads'
        prepared.mkdir()
        (prepared / 'manifest.json').write_text(json.dumps({'normalized_ids': {'ont': 'read'}}))
        with gzip.open(prepared / 'read_ids.tsv.gz', 'wt') as out:
            out.write('converted_id\toriginal_id\nread_1\tx\nread_2\tx\nread_3\ty\nread_4\ty\n')
        verifier = BoundaryVerifier(SimpleNamespace(out=self.root), [], self.root)
        maps = db.normalized_read_maps(verifier.base)
        ids = {'read_1', 'read_2', 'read_3'}
        rows = [('ont', dict(name=name, primary=True)) for name in ids]
        self.assertEqual(verifier._independent_witnesses(ids, rows, maps), {'read_1', 'read_3'})
        verifier.assembly_reads = {'read_4'}
        self.assertEqual(verifier._independent_witnesses(ids, rows, maps), {'read_1'})
        # Dual-platform shared normalized prefix: an assembly read from ONT absent from HiFi map must not crash.
        hifi_dir = self.root / 'hifi_ext'
        ont_dir = self.root / 'ont_ext'
        hifi_dir.mkdir(); ont_dir.mkdir()
        (hifi_dir / 'hifi_reads.fa').write_text('>read_1\nACGT\n')
        (ont_dir / 'ont_reads.fa').write_text('>read_1\nACGT\n')
        with gzip.open(hifi_dir / 'read_ids.tsv.gz', 'wt') as out:
            out.write('converted_id\toriginal_id\nread_1\th1\nread_2\th2\n')
        with gzip.open(ont_dir / 'read_ids.tsv.gz', 'wt') as out:
            out.write('converted_id\toriginal_id\nread_3\ty\nread_4\ty\n')
        (prepared / 'manifest.json').write_text(json.dumps({'normalized_ids': {'hifi': 'read', 'ont': 'read'}}))
        (prepared / 'hifi_reads.fa').symlink_to(hifi_dir / 'hifi_reads.fa')
        (prepared / 'ont_reads.fa').symlink_to(ont_dir / 'ont_reads.fa')
        maps2 = db.normalized_read_maps(verifier.base)
        rows2 = [('hifi', dict(name='read_1', primary=True)),
                 ('hifi', dict(name='read_2', primary=True)),
                 ('ont', dict(name='read_3', primary=True))]
        verifier.assembly_reads = {'read_4'}
        self.assertEqual(verifier._independent_witnesses({'read_1', 'read_2', 'read_3'}, rows2, maps2),
                         {'read_1', 'read_2'})
        # Missing assembly ID across all matching platform maps still fails closed.
        verifier.assembly_reads = {'read_999'}
        with self.assertRaises(ValueError):
            verifier._independent_witnesses({'read_1', 'read_2'}, rows2, maps2)

    def test_medium_chain_and_subthreshold_legacy_fallback(self):
        # Feed tiny deterministic show-coords rows through the actual adapter,
        # including its lower-identity 2 kb second pass.
        left = Version.capture('L', 1, self.fa('left', self.dna(12000)))
        right = Version.capture('R', 1, self.fa('right', self.dna(12000)))
        tools = {name: sys.executable for name in ('nucmer', 'delta-filter', 'show-coords')}
        adapter = MummerOverlap(self.root / 'pairs', 500, tools=tools)
        adapter.validator = SimpleNamespace(sources=['fixture'])
        rows = ('1 3000 6001 9000 3000 3000 99 12000 12000 0 0 right left\n'
                '3001 6000 9001 12000 3000 3000 99 12000 12000 0 0 right left\n')

        def emit(directory, name, command, inputs, output, **kwargs):
            if name == 'show-coords':
                output.write_text(rows.replace(' ', '\t'))

        with patch.object(adapter, '_stage', side_effect=emit):
            matches, *_ = adapter._compare(left, right, sequences=None)
            hit, = matches
            self.assertEqual(hit.evidence['alignment_type'], 'collinear_chain')
            self.assertTrue(hit.evidence['requires_seam_read_support'])
            rows = '1 6000 6001 12000 6000 6000 98.4 12000 12000 0 0 right left\n'
            matches, *_ = adapter._compare(left, right, sequences=None)
            self.assertFalse(matches)

    def test_thresholds_orientation_and_unverified_default(self):
        for size, lclip, rclip in ((5000, 0, 0), (9999, 0, 0), (15000, 3000, 0), (20000, 0, 2100), (15000, 0, 500)):
            hit, = self.parse(size, 98.5, lclip, rclip)
            self.assertTrue(hit.evidence['requires_seam_read_support'])
            self.assertFalse(self.parse(size, 98.49, lclip, rclip))
            self.assertFalse(self.parse(size, 99, lclip, rclip, reads=False))
            self.assertFalse(self.parse(size, 99, lclip, rclip, reverse=True))
        for size, lclip, rclip in ((4999, 0, 0), (14999, 0, 2100), (20000, 3001, 0), (20000, 0, 10000)):
            self.assertFalse(self.parse(size, 99, lclip, rclip))


@unittest.skipUnless(all(shutil.which(t) for t in ('minimap2', 'nucmer', 'delta-filter', 'show-coords')),
                     'tiny native alignment tools required')
class SeamTests(Fixture):
    def run_pair(self, size, overhang, *, original_overhang=False):
        prefix, shared, suffix = self.dna(6000), self.dna(size), self.dna(6000)
        left_seq = prefix + shared
        right_seq = self.dna(overhang) + self.mutate(shared, 100) + suffix
        truth = left_seq + suffix
        left = Version.capture('L', 0, self.fa('left', left_seq))
        extension = bool(overhang and not original_overhang)
        right = Version.capture('R', int(extension), self.fa('right', right_seq))
        right_seed = self.fa('seed', suffix) if extension else right.path
        seeds = [('L', 'rightward', left.path), ('R', 'leftward', right_seed)]
        adapter = MummerOverlap(self.root / 'pairs', 500)
        self.assertEqual(adapter(left, right), [])
        reads = self.root / 'reads.fa'
        seam = len(left_seq)
        reads.write_text(f'>a\n{truth[seam-2000:seam+1800]}\n>b\n{truth[seam-1700:seam+2100]}\n')
        adapter.configure_boundaries(SimpleNamespace(thread=1, reads_info={'working_hifi': str(reads)}), seeds)
        if overhang > 3000 or original_overhang:
            self.assertFalse(adapter(left, right))
            return adapter.diagnostic(left, right)['reason']
        adapter.exclude_assembly_reads({'a'})
        self.assertFalse(adapter(left, right))
        self.assertIn('insufficient_spanning_reads', adapter.diagnostic(left, right)['reason'])
        adapter.exclude_assembly_reads(set())
        hit, = adapter(left, right)
        self.assertEqual(hit.evidence['alignment_type'], 'near_terminal_overlap' if overhang else 'medium_overlap')
        self.assertTrue(hit.evidence['requires_seam_read_support'])
        self.assertEqual(joined_sequence(hit, left, right), truth)
        self.assertEqual(load_plan(hit.evidence)['summary']['overlap_seam'], {'cut': seam, 'reads': ['a', 'b']})
        # A fresh source with no spanning reads cannot reuse an earlier acceptance.
        nonspan = self.fa('nonspan', prefix[:3000])
        adapter.configure_boundaries(SimpleNamespace(thread=1, reads_info={'working_hifi': str(nonspan)}), seeds)
        self.assertFalse(adapter(left, right))
        self.assertIn('insufficient_spanning_reads', adapter.diagnostic(left, right)['reason'])

    def test_medium_original_overlap(self):
        self.run_pair(6000, 0)

    def test_near_terminal_extension_overhang(self):
        self.run_pair(20000, 2100)

    def test_deep_internal_even_with_reads(self):
        self.assertEqual(self.run_pair(20000, 10000), 'non_terminal_alignment')

    def test_unrelated_original_tip_is_not_disposable_extension(self):
        self.assertEqual(self.run_pair(20000, 2100, original_overhang=True),
                         'ambiguous_or_unmapped_original_R_boundary')

    def test_restored_right_flank_requires_reads_at_join_not_clamped_gap_boundary(self):
        prefix, shared, suffix = self.dna(6000), self.dna(20000), self.dna(6000)
        left = Version.capture('L', 1, self.fa('extendedL', prefix + shared))
        right = Version.capture('R', 1, self.fa('extendedR', self.dna(2100) + shared + suffix))
        seeds = [('L', 'rightward', self.fa('seedL', prefix)),
                 ('R', 'leftward', self.fa('seedR', shared[-5000:] + suffix))]
        adapter = MummerOverlap(self.root / 'pairs', 500)
        truth = prefix + shared + suffix
        for cut in (21000, 26000):
            reads = self.root / f'window-{cut}.fa'
            reads.write_text(''.join(f'>r{i}\n{truth[cut-1500+i:cut+1500+i]}\n' for i in range(2)))
            adapter.configure_boundaries(SimpleNamespace(thread=1, reads_info={'working_hifi': str(reads)}), seeds)
            matches = adapter(left, right)
            if cut == 21000:
                self.assertFalse(matches)
                self.assertIn('insufficient_spanning_reads', adapter.diagnostic(left, right)['reason'])
            else:
                hit, = matches
                self.assertEqual(joined_sequence(hit, left, right), truth)
                self.assertEqual(load_plan(hit.evidence)['summary']['overlap_seam']['cut'], cut)

    def test_wave7_disjoint_window_screening_includes_rescued_seam(self):
        # Force Wave 7 multi-slice window screening (threshold=1 byte) on a rescued
        # gap-mode near-terminal overlap whose seam is far (>15 kb) from both gap boundaries.
        prefix = self.dna(6000)
        gap_left = self.dna(18000)
        shared = self.dna(16000)
        gap_right = self.dna(18000)
        suffix = self.dna(6000)
        left = Version.capture('L', 1, self.fa('extL', prefix + gap_left + shared))
        right = Version.capture('R', 1, self.fa('extR', self.dna(2100) + shared + gap_right + suffix))
        seeds = [('L', 'rightward', self.fa('seedL', prefix)),
                 ('R', 'leftward', self.fa('seedR', suffix))]
        truth = prefix + gap_left + shared + gap_right + suffix
        seam = len(prefix) + len(gap_left) + len(shared)  # 40,000 bp (far from 6,000 and 58,000)
        reads = self.root / 'windowed_reads.fa'
        reads.write_text(
            f'>s0\n{truth[seam-1800:seam+1800]}\n'
            f'>s1\n{truth[seam-1700:seam+1900]}\n'
            f'>distant\n{truth[15000:19000]}\n'
        )
        adapter = MummerOverlap(self.root / 'pairs-w7', 500)
        adapter.configure_boundaries(SimpleNamespace(thread=1, reads_info={'working_hifi': str(reads)}), seeds)
        adapter.validator.WINDOW_SCREEN_THRESHOLD_BYTES = 1
        hit, = adapter(left, right)
        self.assertEqual(hit.evidence['alignment_type'], 'near_terminal_overlap')
        self.assertEqual(joined_sequence(hit, left, right), truth)
        self.assertEqual(load_plan(hit.evidence)['summary']['overlap_seam'], {'cut': seam, 'reads': ['s0', 's1']})
