"""Target retrieval, single-ended decision and integrity; real batch fixtures."""
import csv
import json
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

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"bin"))
from TelomereTargets import (POLICY, TargetIndex, TelomereTargets, seed_code,
                             query_seeds, prefix_projection, publish_check)
from Bio import SeqIO
import TelomereTargets as T
import TelSeekerPart1 as P
import TelSeekerPart2 as S


def dna(n, seed=1):
    rng=random.Random(seed)
    return ''.join(rng.choice('ACGT') for _ in range(n))


def write_fasta(path, records):
    path=Path(path)
    path.write_text(''.join(f'>{name}\n{seq}\n' for name,seq in records))
    return path


class IndexTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)

    def index(self,records):
        pool=write_fasta(self.root/'pool.fa',records)
        item=TargetIndex(pool,self.root/'shared')
        self.addCleanup(item.close)
        return item

    def test_tandem_repeats_are_not_query_anchors(self):
        for pattern in ('A','AG','TTAGGG','CCCTAA','ACGTTAGCCAAT'):
            word=(pattern*30)[:21]
            self.assertIsNone(seed_code(word),pattern)
        self.assertEqual(query_seeds('TTAGGG'*200),{})
        self.assertTrue(query_seeds(dna(1000)))

    def test_complete_sampled_seed_retrieval_across_all_twenty_phases(self):
        shared=dna(40,20)
        item=self.index([(f'r{i}',dna(i,300+i)+shared+dna(31,200+i)) for i in range(20)])
        self.assertEqual(len(item.candidates(query_seeds(shared))),20)

    def test_identical_records_deduplicated_but_read_ids_not_fabricated(self):
        seq=dna(700)
        item=self.index([('one',seq),('one',seq),('two',seq),('one',dna(700,2))])
        self.assertEqual(item.manifest['raw_records'],4)
        self.assertEqual(item.manifest['indexed_records'],3)
        self.assertEqual(item.manifest['distinct_read_ids'],2)
        self.assertEqual(item.manifest['duplicate_records'],1)

    def test_index_reused_without_rebuild_and_unrelated_sources_share_by_content(self):
        pool=write_fasta(self.root/'a.fa',[('r',dna(1000))])
        other=self.root/'b.fa';shutil.copyfile(pool,other)
        first=TargetIndex(pool,self.root/'shared');first.close()
        with patch.object(TargetIndex,'_build',side_effect=AssertionError('rebuild')):
            second=TargetIndex(other,self.root/'shared')
            second.close()
        self.assertEqual(first.directory,second.directory)

    def test_corrupt_index_is_not_rebuilt_or_accepted(self):
        item=self.index([('r',dna(700))])
        path=item.directory/'targets.fa';path.write_text(path.read_text().replace('A','C',1))
        with self.assertRaisesRegex(ValueError,'Changed completed'):
            TargetIndex(item.pool,self.root/'shared')

    def test_projection_preserves_chromosome_and_handles_insertions(self):
        ref='ACGTTGCACT'
        self.assertEqual(prefix_projection(ref,ref+'GG'),len(ref))
        self.assertEqual(prefix_projection(ref,'ACGTTAGCACTGG'),len(ref)+1)
        self.assertIsNone(prefix_projection('A','CAA'))
        self.assertIsNone(prefix_projection(ref,'T'*20))

    def test_invalid_sequences_fail_before_index_publication(self):
        with self.assertRaisesRegex(ValueError,'Invalid telomere'):
            self.index([('r','ACGT?')])
        self.assertFalse(list((self.root/'shared').glob('*/index.json')))


    def test_workers_share_one_completed_index_construction(self):
        from concurrent.futures import ThreadPoolExecutor
        pool=write_fasta(self.root/'shared-pool.fa',[('a',dna(1500)),('b',dna(1500,2))])
        def build(_):
            item=TargetIndex(pool,self.root/'shared')
            try:
                return item.directory,item.manifest['indexed_records']
            finally:
                item.close()
        with ThreadPoolExecutor(max_workers=2) as workers:
            results=list(workers.map(build,range(2)))
        self.assertEqual(results[0],results[1])
        self.assertEqual(len(list((self.root/'shared').glob('*/index.json'))),1)


    def test_ambiguous_iupac_bases_are_retained_but_never_anchor_seeds(self):
        sequence=dna(700)+'RYSWKMBDHVN'+dna(700,2)
        item=self.index([('ambiguous',sequence)])
        self.assertEqual(item.record(1)[1],sequence)
        self.assertEqual(item.candidates(query_seeds(sequence)),[1])
        self.assertIsNone(seed_code('ACGTRYSWKMBDHVNACGTAC'))

    def test_bulk_postings_are_exact_definition_not_approximate_prefilter(self):
        records=[('a',dna(1400)),('b',dna(1700,3)),('c','TTAGGG'*300)]
        item=self.index(records)
        expected=[]
        for number,(_,seq) in enumerate(records,1):
            codes={seed_code(seq[pos:pos+21]) for pos in range(0,len(seq)-20,20)}
            expected.extend((code,number) for code in codes if code is not None)
        actual=[tuple(row) for row in item.db.execute('SELECT code,number FROM seeds ORDER BY code,number')]
        self.assertEqual(actual,sorted(expected))
        self.assertEqual(item.manifest['builder'],'sequential-postings-then-covering-index')


TOOLS=bool(shutil.which('minimap2'))
MUMMER_TOOLS=all(shutil.which(t) for t in ('nucmer','delta-filter','show-coords'))


@unittest.skipUnless(TOOLS,'minimap2 is required for real batched telomere fixtures')
class BatchSearchTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)
        self.chrom=dna(18000,81)
        self.tail=dna(400,82)+'TTAGGG'*60
        self.query=write_fasta(self.root/'chr.fa',[('chr',self.chrom)])

    def targets(self,records,*,name='pool',end='R'):
        pool=write_fasta(self.root/(name+'.fa'),records)
        item=TelomereTargets(pool,self.root/'shared',self.root/(name+'-alignments'))
        self.addCleanup(item.close)
        return item

    def test_best_read_not_first_hit_and_single_batched_tool_chain(self):
        bad=list(self.chrom[-12000:])
        for i in range(100,len(bad)-100,91):
            bad[i]='A' if bad[i]!='A' else 'C'
        records=[('bad-first',''.join(bad)+self.tail),('z-best',self.chrom[-12000:]+self.tail),
                 ('y-support',self.chrom[-11000:]+self.tail)]
        item=self.targets(records)
        real=subprocess.run
        with patch('TelomereTargets.subprocess.run',wraps=real) as calls:
            root,result=item.search(self.query,'R')
        self.assertEqual(len(calls.call_args_list),1)
        self.assertIn('minimap2', Path(calls.call_args_list[0].args[0][0]).name)
        self.assertEqual(result['read_id'],'z-best')
        self.assertEqual(str(SeqIO.read(result['linker_file'],'fasta').seq),self.chrom+self.tail)
        self.assertEqual(result['support_count_lower_bound'],2)
        d=json.loads((root/'connection-diagnostics.json').read_text())
        self.assertEqual(d['refined_records'],3)
        self.assertEqual(d['aligner'],'minimap2')
        self.assertIn('minimap2', d['aligner_tools'])
        self.assertNotIn('nucmer', d['aligner_tools'])
        self.assertTrue((root/'batch-000001'/'minimap2.json').is_file())
        self.assertFalse((root/'batch-000001'/'nucmer.json').exists())
        self.assertIsNone(d['candidate_cap'])
        other=self.targets(list(reversed(records)),name='reordered')
        _,again=other.search(self.query,'R')
        self.assertEqual(again['read_id'],result['read_id'])
        self.assertEqual(str(SeqIO.read(again['linker_file'],'fasta').seq),self.chrom+self.tail)

    def test_later_supported_candidate_beats_unsupported_highest_rank(self):
        other=dna(400,902)+'TTAGGG'*60
        item=self.targets([('unsupported',self.chrom[-13000:]+other),
                           ('supported',self.chrom[-12000:]+self.tail),
                           ('witness',self.chrom[-11000:]+self.tail)])
        root,result=item.search(self.query,'R')
        self.assertEqual(result['read_id'],'supported')
        support=json.loads((root/'connection-support.json').read_text())['attempted']
        self.assertEqual([r['status'] for r in support],['insufficient_support','supported'])

    def test_duplicate_read_id_is_not_independent_support(self):
        seq=self.chrom[-12000:]+self.tail
        item=self.targets([('same',seq),('same',seq)])
        root,result=item.search(self.query,'R')
        self.assertIsNone(result)
        d=json.loads((root/'connection-diagnostics.json').read_text())
        self.assertEqual(d['reason'],'insufficient_read_support')
        self.assertEqual(d['distinct_read_ids'],1)

    def test_left_end_preserves_entire_chromosome(self):
        prefix='CCCTAA'*60+dna(400,90)
        item=self.targets([('best',prefix+self.chrom[:12000]),('support',prefix+self.chrom[:11000])])
        _,result=item.search(self.query,'L')
        self.assertIsNotNone(result)
        self.assertEqual(str(SeqIO.read(result['linker_file'],'fasta').seq),prefix+self.chrom)

    def test_large_unrelated_pool_not_scanned_one_read_at_a_time(self):
        records=[(f'decoy{i}',dna(300,1000+i)+'TTAGGG'*40) for i in range(1500)]
        records += [('best',self.chrom[-12000:]+self.tail),('support',self.chrom[-11000:]+self.tail)]
        item=self.targets(records)
        root,result=item.search(self.query,'R')
        d=json.loads((root/'connection-diagnostics.json').read_text())
        self.assertEqual(d['pool_records'],1502)
        self.assertEqual(d['retrieved_records'],2)
        self.assertEqual(result['read_id'],'best')
        self.assertFalse(list(root.glob('temp_*.fa')))

    def test_repeat_only_query_never_runs_alignment_or_assigns_locus(self):
        write_fasta(self.query,[('repeat','TTAGGG'*3000)])
        item=self.targets([('a','TTAGGG'*3000),('b','TTAGGG'*3000)])
        with patch('FamilyOverlap.subprocess.run',side_effect=AssertionError('repeat-only mapping')):
            root,result=item.search(self.query,'R')
        self.assertIsNone(result)
        self.assertEqual(json.loads((root/'connection-diagnostics.json').read_text())['reason'],
                         'no_sampled_nonrepeat_anchor')

    def test_search_and_published_evidence_resume_without_tools(self):
        item=self.targets([('best',self.chrom[-12000:]+self.tail),('support',self.chrom[-11000:]+self.tail)])
        dest=self.root/'direct.check'
        result=publish_check(item,self.query,'R',dest,0)
        stamps={p.name:p.stat().st_mtime_ns for p in dest.iterdir()}
        with patch('FamilyOverlap.subprocess.run',side_effect=AssertionError('rerun')):
            again=publish_check(item,self.query,'R',dest,0)
        self.assertEqual(result,again)
        self.assertEqual(stamps,{p.name:p.stat().st_mtime_ns for p in dest.iterdir()})
        (dest/'candidates.tsv').write_text('tampered')
        with self.assertRaisesRegex(ValueError,'Changed published'):
            publish_check(item,self.query,'R',dest,0)

    def test_tools_and_completed_cache_corruption_are_errors(self):
        item=self.targets([('best',self.chrom[-12000:]+self.tail),('support',self.chrom[-11000:]+self.tail)])
        root,_=item.search(self.query,'R')
        (root/'batch-000001'/'alignment.coords').write_text('corrupt')
        with self.assertRaisesRegex(ValueError,'Changed completed'):
            item.search(self.query,'R')

    def test_pool_mutation_during_open_index_is_rejected(self):
        item=self.targets([('best',self.chrom[-12000:]+self.tail),('support',self.chrom[-11000:]+self.tail)])
        item.index.pool.write_text(item.index.pool.read_text().replace('A','C',1))
        with self.assertRaisesRegex(ValueError,'pool changed'):
            item.search(self.query,'R')

    def test_negative_search_is_cached_with_reason(self):
        item=self.targets([('one',self.chrom[-12000:]+self.tail)])
        root,result=item.search(self.query,'R');self.assertIsNone(result)
        with patch('FamilyOverlap.subprocess.run',side_effect=AssertionError('rerun')):
            self.assertIsNone(item.search(self.query,'R')[1])
        self.assertEqual(json.loads((root/'connection-diagnostics.json').read_text())['reason'],
                         'insufficient_read_support')


    def test_round_zero_public_path_and_extension_skip_are_integrity_checked(self):
        from TelSeekerPart2 import check_single_chr_end, extend_single_chr_end
        work=self.root/'chr.R';work.mkdir()
        write_fasta(work/'seed.fa',[('chr',self.chrom)])
        write_fasta(work/'telo.reads.fa',[('best',self.chrom[-12000:]+self.tail),
                                        ('support',self.chrom[-11000:]+self.tail)])
        direct=check_single_chr_end('chr.R',work)
        self.assertTrue(direct['success'],direct)
        skipped=extend_single_chr_end('chr.R',work,self.root,10,41,1,500,max_rounds=0)
        self.assertTrue(skipped['success'],skipped)
        self.assertTrue(skipped['skipped'])
        (work/'direct.check'/'connection-support.json').write_text('{}')
        broken=extend_single_chr_end('chr.R',work,self.root,10,41,1,500,max_rounds=0)
        self.assertTrue(broken.get('error'))
        self.assertFalse(broken['success'])

    def test_single_family_checkpoint_records_new_target_evidence_and_reuses_it(self):
        from TelSeekerPart2 import TelomereExtender
        from FamilyTelomere import run_telomere, load_telomere_result
        from ExtensionFamilies import AttemptResult
        work=self.root/'chr.R';work.mkdir()
        write_fasta(work/'seed.fa',[('chr',self.chrom[:9000])])
        write_fasta(work/'telo.reads.fa',[('best',self.chrom[-12000:]+self.tail),
                                        ('support',self.chrom[-11000:]+self.tail)])
        (work/'processed_reads').mkdir()
        reads=write_fasta(work/'processed_reads'/'hifi_reads.fa',[('r',self.chrom)])
        (work/'hifi_reads_part').mkdir()
        write_fasta(work/'hifi_reads_part'/'part1.fa',[('r',self.chrom)])
        index=SeqIO.index_db(str(work/'hifi_reads.idx'),[str(reads)],'fasta');index.close()
        (work/'HiFi.reads.stat').write_text('SeedLength 9000\nMaxLength 18000\n')
        item=TelomereExtender('chr.R',work,work,10,41,1,500,max_rounds=2,
                             max_extension_length=100000,original_hifi=str(reads))
        self.addCleanup(item.extension_checker.close)
        self.addCleanup(item.base.readsDict.close)
        middle=write_fasta(self.root/'middle.fa',[('chr',self.chrom[:14000])])
        versions=iter([middle,self.query])
        result=run_telomere(item,extend=lambda family,directory:AttemptResult(str(next(versions))))
        self.assertTrue(result['success'])
        self.assertEqual(result['rounds'],2)
        self.assertEqual(result['total_extension_length'],9000)
        manifest=load_telomere_result(work/'extension')
        self.assertEqual(manifest['rounds'][0]['target_search']['reason'],'no_eligible_alignment')
        self.assertEqual(manifest['rounds'][1]['target_search']['reason'],'connected')
        self.assertEqual(len(json.loads((work/'extension'/'families.json').read_text())['families']),1)
        with patch('FamilyOverlap.subprocess.run',side_effect=AssertionError('rerun')):
            resumed=run_telomere(item,extend=lambda *args: (_ for _ in ()).throw(AssertionError('extension rerun')))
        self.assertEqual(result,resumed)


    def test_failed_tool_is_error_not_cached_biological_no_hit(self):
        item=self.targets([('best',self.chrom[-12000:]+self.tail),('support',self.chrom[-11000:]+self.tail)])
        with patch('FamilyOverlap.subprocess.run',side_effect=subprocess.CalledProcessError(2,['nucmer'])):
            with self.assertRaises(subprocess.CalledProcessError):
                item.search(self.query,'R')
        self.assertFalse(list(item.directory.glob('*/search.json')))

    def test_malformed_tool_coordinates_fail_before_publishing_decision(self):
        item=self.targets([('best',self.chrom[-12000:]+self.tail),('support',self.chrom[-11000:]+self.tail)])
        original=item.aligner._stage
        def malformed(directory,name,command,inputs,output,**kwargs):
            original(directory,name,command,inputs,output,**kwargs)
            if name=='coords':
                Path(output).write_text('malformed\n')
        with patch.object(item.aligner,'_stage',side_effect=malformed):
            with self.assertRaisesRegex(ValueError,'Malformed'):
                item.search(self.query,'R')
        self.assertFalse(list(item.directory.glob('*/search.json')))

    def test_legacy_direct_log_is_not_a_completed_receipt(self):
        item=self.targets([('best',self.chrom[-12000:]+self.tail),('support',self.chrom[-11000:]+self.tail)])
        dest=self.root/'direct.check';dest.mkdir()
        (dest/'direct.check.log').write_text('Status: SUCCESS\n')
        with self.assertRaisesRegex(ValueError,'Legacy'):
            publish_check(item,self.query,'R',dest,0)

    def test_two_orientations_of_same_id_are_not_two_supporting_reads(self):
        seq=self.chrom[-12000:]+self.tail
        item=self.targets([('same',seq),('same',self.chrom[-11000:]+self.tail)])
        root,result=item.search(self.query,'R')
        self.assertIsNone(result)
        self.assertEqual(json.loads((root/'connection-diagnostics.json').read_text())['distinct_read_ids'],1)

    def test_direct_manager_does_not_swallow_operational_failure(self):
        from TelSeekerPart2 import DirectConnectionChecker
        manager=DirectConnectionChecker(self.root,['chr.R'],{'chr.R':self.root},max_workers=1)
        with patch('TelSeekerPart2.check_single_chr_end',return_value={'chr_end':'chr.R','success':False,'error':'tool failed'}):
            with self.assertRaisesRegex(RuntimeError,'tool failed'):
                manager.run_checks()


    def test_batches_are_not_candidate_cap_or_per_batch_first_hit(self):
        with patch.dict(POLICY,{'batch_records':1}):
            item=self.targets([('short',self.chrom[-10500:]+self.tail),
                               ('support',self.chrom[-11000:]+self.tail),
                               ('best-last-batch',self.chrom[-12000:]+self.tail)])
            root,result=item.search(self.query,'R')
        d=json.loads((root/'connection-diagnostics.json').read_text())
        self.assertEqual(d['alignment_batches'],3)
        self.assertEqual(d['refined_records'],3)
        self.assertEqual(result['read_id'],'best-last-batch')
        self.assertEqual(len(list(root.glob('batch-*'))),3)


def old_count(s, patterns, k, mm):
    i = n = 0; s = s.upper()
    while i+k <= len(s):
        hit = any(sum(x != y for x,y in zip(s[i:i+k],p)) <= mm for p in patterns)
        n += hit; i += k if hit else 1
    return n


class TerminalSpeedTests(unittest.TestCase):
    def test_randomized_exact_counts_classifications_and_screen(self):
        rng = random.Random(831)
        for motif in ('A', 'AT', 'TTA', 'TTTAGGG', 'ACGTN', 'ACGTACTGACGTG'):
            k=len(motif); pats=P._strand_patterns(motif)
            samples=['', 'aN', motif*19, P.get_reverse_complement(motif)*21,
                     motif*18+'NN'+P.get_reverse_complement(motif)*18, 'N'*14]
            samples += [''.join(rng.choices('aCGTNRY', k=rng.randrange(110))) for _ in range(36)]
            for s in samples:
                for mm in (0,1,2):
                    for words in pats:
                        self.assertEqual(P.count_terminal_telomere_hits(s,words,k,mm),old_count(s,words,k,mm))
                    if mm==2:
                        with self.assertRaises(ValueError): P.classify_read_by_terminal_telomere(s,motif,8,.6,mm)
                        continue
                    with patch.object(P,'count_terminal_telomere_hits',side_effect=old_count):
                        expected=P.classify_read_by_terminal_telomere(s,motif,8,.6,mm)
                    self.assertEqual(P.classify_read_by_terminal_telomere(s,motif,8,.6,mm),expected)
                    reject=P._cannot_pass(s[:8*k].upper(),s[-8*k:].upper(),motif,8,.6,mm)
                    self.assertFalse(reject and expected['passed'])

    def test_fast_counter_does_not_enter_the_python_hamming_loop(self):
        words = P._strand_patterns('TTTAGGG')[0]
        seq = ('TTNAGGGTTTAGGG' * 1000)
        expected = old_count(seq, words, 7, 1)
        with patch.object(P, '_hamming_distance', side_effect=AssertionError('slow path')):
            self.assertEqual(P.count_terminal_telomere_hits(seq, words, 7, 1), expected)

    def test_incompatible_diagonals_and_reverse_competing_copy(self):
        ref = dna(80000, 13); grid = T.ReachableGrid(ref, T.query_seeds(ref), (0,6000))
        seq = list('N'*1500)
        for p,j in ((50,50),(350,1000),(650,200)): seq[j:j+21] = ref[p:p+21]
        seq = ''.join(seq)
        self.assertTrue(grid.possible(seq,0,6000))
        self.assertFalse(grid.compatible_diagonal(seq,(0,6000),len(ref),'L',5,500))
        cert = T.CropCertificate(ref, 'L', 10000)
        batch = [({},ref[:1000])]
        self.assertTrue(cert.permits(batch,0,22000))
        batch.append(({},ref[45000:45500].translate(T._RC)[::-1]))
        self.assertFalse(cert.permits(batch,0,22000))

    def test_stage_and_live_tail_grants(self):
        from multiprocessing import Value
        self.assertEqual(S.stage_budget(2,8,[1,2,3]),(2,8))
        self.assertEqual(S.stage_budget(2,8,[1]),(1,16))
        remaining=Value('i',3)
        with patch.object(S,'_stage_grant',(remaining,2,16)):
            self.assertEqual(S._current_threads(8),8)
            S._run_end(lambda:None,()); self.assertEqual(S._current_threads(8),8)
            S._run_end(lambda:None,()); self.assertEqual(S._current_threads(8),16)
            extender=SimpleNamespace(threads=8,base=SimpleNamespace(thread=8))
            S.TelomereExtender.refresh_round_threads(extender)
            self.assertEqual(extender.base.thread,16)

    def test_full_unique_keys_and_offphase_rescue(self):
        ref=dna(60000,9); ref=ref[:40000]+ref[200:221]+ref[40021:]
        keys=T.query_seeds(ref); self.assertNotIn(T.seed_code(ref[200:221]),keys)
        q=list('N'*1400); q[:21]=ref[30000:30021]
        for p,j in ((50,61),(350,361),(650,661)): q[j:j+21]=ref[p:p+21]
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); index=T.TargetIndex(write_fasta(root/'reads.fa',[('r',''.join(q)),('far',ref[49000:50000])]),root/'idx')
            try:
                a,b,grid=index.plan(ref,keys,'L',500,80,400)
                self.assertEqual(a,index.candidates(keys)); self.assertEqual(b,{1})
                self.assertNotIn(1,index.candidates({k:p for k,p in keys.items() if p<5300}))
                self.assertTrue(grid.compatible_diagonal(''.join(q),(0,5300),len(ref),'L',500,400))
                self.assertEqual(T.terminal_window(len(ref),1400,'R',500,40),(0,len(ref)))
            finally: index.close()


@unittest.skipUnless(TOOLS, 'native minimap2 required')
class NativeSpeedTests(unittest.TestCase):
    def test_both_windows_match_full_native_winner_support_coordinates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); ref=dna(90000,23); source=write_fasta(root/'ref.fa',[('c',ref)])
            for end in ('L','R'):
                tail=dna(620,82); reads=[('a',tail+ref[:12000] if end=='L' else ref[-12000:]+tail),
                                         ('b',tail+ref[:11000] if end=='L' else ref[-11000:]+tail)]
                pool=write_fasta(root/(end+'.fa'),reads)
                def run(label, oracle=False):
                    t=T.TelomereTargets(pool,root/'idx',root/(end+label),threads=2)
                    try:
                        if oracle:
                            with patch.object(T,'terminal_window',side_effect=lambda n,*args:(0,n)):
                                d,hit=t.search(source,end)
                        else: d,hit=t.search(source,end)
                        self.assertIsNotNone(hit)
                        return (hit['read_id'],hit['alignment'],(d/'linker.fa').read_bytes(),
                                (d/'connection-support.json').read_bytes()), hit['diagnostics'], t.extension_limit
                    finally:t.close()
                legacy,_,_=run('oracle',True);current,diag,limit=run('current')
                self.assertEqual(legacy,current)
                if limit: self.assertEqual(diag['cropped_records'],2)
                # A competing seed on the opposite strand still changes native context.
                competitor=ref[43000:43500].translate(T._RC)[::-1]
                pool=write_fasta(root/(end+'-decoy.fa'),[(i,s+competitor) for i,s in reads]); oracle,_,_=run('oracle2',True)
                fallback,d,_=run('safe');self.assertEqual(oracle,fallback);self.assertEqual(d['full_context_fallback_batches'],1)

    def test_out_of_order_batches_reduce_in_order_and_reproduce_receipt(self):
        with tempfile.TemporaryDirectory() as tmp, patch.dict(T.POLICY,{'batch_records':1}):
            root=Path(tmp); ref=dna(14000,1); source=write_fasta(root/'ref.fa',[('c',ref)])
            pool=write_fasta(root/'reads.fa',[(str(i),ref[-11000:]+dna(400,i)) for i in range(3)])
            t=T.TelomereTargets(pool,root/'idx',root/'align',threads=1)
            try:
                d,_=t.search(source,'R'); receipt=json.loads((d/'search.json').read_text())
                shutil.rmtree(d);third=threading.Event();stage=t.aligner._stage;order=[];eligible=T._eligible
                def delayed(directory,name,*args,**kw):
                    if directory.name=='batch-000001' and name in ('minimap2','nucmer'): self.assertTrue(third.wait(20))
                    result=stage(directory,name,*args,**kw)
                    if directory.name=='batch-000003' and name=='coords': third.set()
                    return result
                def traced(a,*args):order.append(a['qry_id']);return eligible(a,*args)
                t.threads=2
                with patch.object(t.aligner,'_stage',side_effect=delayed),patch.object(T,'_eligible',side_effect=traced):
                    again,_=t.search(source,'R')
                self.assertEqual(order,sorted(order));self.assertEqual(set(order),{'0','1','2'})
                new=json.loads((again/'search.json').read_text());self.assertEqual(receipt['connection'],new['connection'])
                for name in ('connection-diagnostics.json','connection-support.json','candidates.tsv'):
                    self.assertEqual(receipt['files'][name],new['files'][name])
                if t.extension_limit: self.assertEqual(receipt,new)
            finally:t.close()

    def test_admit_alignment_resumes_interrupted_coords_with_large_lifted_delta(self):
        """Round-3 #2: Retrying after exit 17 at show-coords preserves verified >1 MiB lifted delta."""
        from FamilyOverlap import MummerOverlap
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            d = root / "batch"; d.mkdir()
            ref = d / "ref.fa"; ref.write_text(">chromosome\n" + "ACGT" * 20 + "\n")
            full_q = d / "full.fa"; full_q.write_text(">chromosome\n" + "ACGT" * 25 + "\n")
            pool = d / "pool.fa"; pool.write_text(">q1\nACGTACGT\n")
            fail_flag = root / "fail_coords"
            fail_flag.touch()
            log = root / "calls.log"
            nucmer_sh = root / "nucmer"
            nucmer_sh.write_text(f"""#!/usr/bin/env python3
import sys, pathlib
pathlib.Path("{log}").open("a").write("nucmer\\n")
p = sys.argv[sys.argv.index("-p") + 1]
lines = ["{ref} {pool}\\n", "NUCMER\\n", ">chromosome q1 80 8\\n"]
lines.append("1 8 1 8 0 0 0\\n0\\n" * 70000)
pathlib.Path(p + ".delta").write_text("".join(lines))
"""); nucmer_sh.chmod(0o755)
            df_sh = root / "delta-filter"
            df_sh.write_text(f"""#!/bin/sh
echo delta-filter >> "{log}"
cat "$2"
"""); df_sh.chmod(0o755)
            sc_sh = root / "show-coords"
            sc_sh.write_text(f"""#!/bin/sh
echo show-coords >> "{log}"
if [ -f "{fail_flag}" ]; then exit 17; fi
echo coords
"""); sc_sh.chmod(0o755)
            aligner = MummerOverlap(d, 10, tools={
                "nucmer": str(nucmer_sh), "delta-filter": str(df_sh), "show-coords": str(sc_sh)
            })
            with self.assertRaises(subprocess.CalledProcessError) as ctx:
                T._admit_alignment(aligner, [], d, ref, pool, full_q, 20, 80, 100)
            self.assertEqual(ctx.exception.returncode, 17)
            lifted = d / "alignment.full-coordinates.delta"
            self.assertGreater(lifted.stat().st_size, 1024 * 1024)
            lifted_mtime_before = lifted.stat().st_mtime_ns
            self.assertTrue((d / "nucmer.json").is_file())
            self.assertTrue((d / "delta-filter.json").is_file())
            self.assertFalse((d / "coords.json").exists())

            # Retry after fixing show-coords: must preserve lifted delta and reuse nucmer + delta-filter!
            fail_flag.unlink()
            T._admit_alignment(aligner, [], d, ref, pool, full_q, 20, 80, 100)
            self.assertEqual(lifted.stat().st_mtime_ns, lifted_mtime_before)
            self.assertTrue((d / "coords.json").is_file())
            self.assertEqual(log.read_text().splitlines(), ["nucmer", "delta-filter", "show-coords", "show-coords"])

            # Negative control: genuinely modifying lifted delta before retry must fail closed!
            (d / "coords.json").unlink()
            lifted.write_bytes(lifted.read_bytes()[:-2] + b"9\n")
            with self.assertRaisesRegex(ValueError, "Cached lifted delta changed"):
                T._admit_alignment(aligner, [], d, ref, pool, full_q, 20, 80, 100)


if __name__=='__main__':
    unittest.main()


class InwardTandemTests(unittest.TestCase):
    @staticmethod
    def plan(rid, tip=10329, side="R", probes=5, length=10000, identity=98.0, array=366):
        return dict(read_id=rid, end_type=side, number=1, unique_probes=list(range(probes)),
                    net=500, array=dict(distal_array_bp=array, distal_offset=0),
                    alignment=dict(ref_len=50000, e1=50000-tip, s1=tip+1,
                                   len1=length, len2=length, identity=identity))

    def test_breakpoint_consensus_negative_controls(self):
        a = self.plan('a')
        b = self.plan('b')
        for other in (self.plan('a'), self.plan('b', probes=4), self.plan('b', identity=97.99),
                      self.plan('b', length=9999), self.plan('b', array=0), self.plan('b', side='L'),
                      self.plan('b', tip=10380),
                      dict(b, net=50 - 10329, array=dict(distal_array_bp=30, distal_offset=50))):
            with self.subTest(other=other):
                self.assertIsNone(T._tandem_consensus([a, other], set(), 'R'))
        for tip in (0, 25001):
            self.assertIsNone(T._tandem_consensus([self.plan(r, tip) for r in 'ab'], set(), 'R'))
        self.assertIsNone(T._tandem_consensus([a], set(), 'R'))
        self.assertIsNone(T._tandem_consensus([a, b], {'a'}, 'R'))
        # Two PacBio subreads from the same ZMW are one physical molecule, not independent support.
        self.assertIsNone(T._tandem_consensus(
            [self.plan('movie/12345/0_5000'), self.plan('movie/12345/5000_10000')], set(), 'R'))
        self.assertIsNone(T._tandem_consensus([a, b, self.plan('c', 10500), self.plan('d', 10500)], set(), 'R'))
        self.assertIsNone(T._tandem_consensus([a, self.plan('b', 10379), self.plan('c', 10429)], set(), 'R'))

    def test_mishima_real_cases_and_shorter_tandem_replacement(self):
        from TelomereEvidence import tandem_target, verified_target_sequence
        from TandemTail import rc
        import TelSeeker as TS
        import TelSeekerVisualizer as TV

        # Replay 06_Mishima-AB NC_141027.1.R (4 ONT reads, tip=10329, net < 0)
        nc27 = [
            dict(read_id=f'ont27_{i}', end_type='R', number=i + 1,
                 unique_probes=[f'P{j:030d}' for j in range(probes)],
                 net=graft - 10329,
                 array=dict(distal_array_bp=arr, distal_offset=off),
                 alignment=dict(ref_len=928129, e1=917800, s1=917800 - length + 1,
                                len1=length, len2=length, identity=ident))
            for i, (length, ident, probes, arr, off, graft) in enumerate((
                (11100, 99.30, 28, 54, 32, 800),
                (22400, 99.45, 30, 720, 35, 1200),
                (35589, 99.54, 32, 1962, 37, 2100),
                (18900, 99.41, 29, 410, 34, 1500),
            ))
        ]
        win27 = T._tandem_consensus(nc27, set(), 'R')
        self.assertIsNotNone(win27)
        self.assertEqual(win27['read_id'], 'ont27_2')
        self.assertEqual(win27['tip_trim_bp'], 10329)
        self.assertEqual(win27['leader_trim_bp'], 37)
        self.assertEqual(win27['cluster_supporting_read_ids'], ['ont27_0', 'ont27_1', 'ont27_2', 'ont27_3'])

        # Replay 06_Mishima-AB NC_141034.1.R (2 ONT reads, tip=10304, net < 0)
        nc34 = [
            dict(read_id='ont34_a', end_type='R', number=1,
                 unique_probes=[f'Q{j:030d}' for j in range(11)],
                 net=900 - 10304, array=dict(distal_array_bp=174, distal_offset=13),
                 alignment=dict(ref_len=928129, e1=917825, s1=917825 - 22088 + 1,
                                len1=22088, len2=22088, identity=99.32)),
            dict(read_id='ont34_b', end_type='R', number=2,
                 unique_probes=[f'Q{j:030d}' for j in range(11)],
                 net=1100 - 10304, array=dict(distal_array_bp=366, distal_offset=0),
                 alignment=dict(ref_len=928129, e1=917825, s1=917825 - 34956 + 1,
                                len1=34956, len2=34956, identity=99.77)),
        ]
        win34 = T._tandem_consensus(nc34, set(), 'R')
        self.assertIsNotNone(win34)
        self.assertEqual(win34['read_id'], 'ont34_b')
        self.assertEqual(win34['tip_trim_bp'], 10304)
        self.assertEqual(win34['leader_trim_bp'], 0)
        self.assertEqual(win34['cluster_supporting_read_ids'], ['ont34_a', 'ont34_b'])

        # Shorter replacement of a 12 kb misassembled non-telomeric tandem tail with an ~8 kb real telomere (net < 0)
        core = 'C' + ''.join(random.Random(219).choices('ACGT', k=12000)) + 'C'
        tail = 'TTA' * 4000  # 12,000 bp misassembled tandem tail
        reference = core + tail
        # Graft is ~8 kb (< 12 kb tail) with a 35 bp distal leader and a 1,800 bp canonical telomere
        graft = 'TTA' * 200 + dna(5600, 301) + 'TTAGGG' * 300
        read_with_leader = core + graft + 'C' * 35
        for side, orient in (('R', str), ('L', rc)):
            with self.subTest(side=side):
                ref_s = orient(reference)
                qry_s = orient(read_with_leader)
                s1 = 1 if side == 'R' else len(tail) + 1
                e1 = len(core) if side == 'R' else len(ref_s)
                s2 = 1 if side == 'R' else len(graft) + 35 + 1
                e2 = len(core) if side == 'R' else len(qry_s)
                aln = dict(end_type=side, identity=99.4, ref_len=len(ref_s), qry_len=len(qry_s),
                           s1=s1, e1=e1, s2=s2, e2=e2, len1=len(core), len2=len(core))
                plan = tandem_target(ref_s, qry_s, aln, 'TTAGGG', 500)
                self.assertIsNotNone(plan)
                self.assertLess(plan['net'], 0)
                self.assertEqual(plan['array']['distal_offset'], 35)
                self.assertEqual(plan['array']['distal_array_bp'], 1800)
                plan['tip_trim_bp'] = len(tail)
                plan['leader_trim_bp'] = 35
                linked = verified_target_sequence(plan, ref_s, qry_s)
                self.assertEqual(linked, orient(core + graft))
                self.assertLess(len(linked), len(ref_s))

        # Never shorten a reference end that already carries a canonical terminal telomere
        existing_tel_ref = core + 'TTAGGG' * 500
        shorter_tel_read = core + 'TTAGGG' * 200
        aln_tel = dict(end_type='R', identity=99.9, ref_len=len(existing_tel_ref),
                       qry_len=len(shorter_tel_read), s1=1, e1=len(core), s2=1, e2=len(core),
                       len1=len(core), len2=len(core))
        self.assertIsNone(tandem_target(existing_tel_ref, shorter_tel_read, aln_tel, 'TTAGGG', 500))

        # Summary & visualizer recognize isolated_tandem_replacement cleanly
        with tempfile.TemporaryDirectory() as tmp:
            info_path = Path(tmp) / 'linker.info'
            info_path.write_text(
                'Chromosome End: NC_141027.1.R\n'
                'Connection Method: isolated_tandem_replacement\n'
                'Support Tier: multi_molecule\n'
                'Status: Direct connection found\n'
                'Extension Rounds: 0\n'
                'Tip Trim: 10329 bp\n'
                'Net Growth: -8367 bp\n'
                'Connected Read: ont27_2\n'
            )
            ts = TS.TelSeeker.__new__(TS.TelSeeker)
            parsed = ts._parse_linker_info(info_path)
            self.assertEqual(parsed['connection_type'], 'isolated_tandem_replacement')
            self.assertEqual(parsed['round_num'], '0')
            self.assertEqual(parsed['support_tier'], 'multi_molecule')
            self.assertEqual(parsed['connected_read'], 'ont27_2')
            vis_info = TV.parse_linker_info(info_path)
            self.assertEqual(vis_info['connection_type'], 'Direct (Tandem)')
            self.assertEqual(vis_info['round_num'], '0')
            part3_dir = Path(tmp) / 'part3'
            part3_dir.mkdir()
            (part3_dir / 'check_part2_jobs.csv').write_text(
                'Chr_end,Extended,Connected_read,Round_num,Connection_type,Support_tier\n'
                'NC_141027.1.R,yes,ont27_2,0,isolated_tandem_replacement,multi_molecule\n'
            )
            stats = TV.parse_part3_integration(part3_dir)
            self.assertEqual(stats['direct_connections'], 1)
            self.assertEqual(stats['extended_ends'], 1)

    @unittest.skipUnless(TOOLS and shutil.which('rg'), 'minimap2 and rg required')
    def test_round_zero_shorter_tandem_replacement_end_to_end(self):
        from TandemTail import rc
        core = 'C' + ''.join(random.Random(223).choices('ACGT', k=12000)) + 'C'
        tail = 'TTA' * 4000  # 12,000 bp misassembled tandem tail
        reference = core + tail
        # Real telomere beyond breakpoint is shorter than the 12 kb redundant tail (~8 kb < 12 kb)
        graft = 'TTA' * 200 + dna(5600, 307) + 'TTAGGG' * 300
        best = core + graft
        other_graft = 'TTA' * 200 + dna(5600, 307)
        other = core + other_graft[:1000] + 'GACC' + other_graft[1004:] + 'TTAGGG' * 250
        for side, orient in (('R', str), ('L', rc)):
            with self.subTest(side=side), tempfile.TemporaryDirectory() as tmp:
                name = 'chr.' + side
                work = Path(tmp) / name
                work.mkdir()
                (work / 'ONT.reads.stat').touch()
                for filename in ('source.genome.fa', 'seed.fa'):
                    write_fasta(work / filename, [('chr', orient(reference))])
                write_fasta(work / 'telo.reads.fa', [
                    ('z', orient(best + 'C' * 35)),
                    ('a', orient(other)),
                ])
                manager = S.DirectConnectionChecker(Path(tmp), [name], {name: work}, max_workers=1, motif='TTAGGG')
                result = manager.run_checks()[name]
                self.assertTrue(result['success'], result)
                receipt = json.loads((work / 'direct.check' / 'telomere-check.json').read_text())
                info = receipt['connection']
                self.assertEqual(info['method'], 'isolated_tandem_replacement')
                self.assertEqual(info['support_tier'], 'multi_molecule')
                self.assertEqual(info['tip_trim_bp'], len(tail))
                self.assertEqual(info['leader_trim_bp'], 35)
                self.assertEqual(info['novel_bases'], len(best) - len(reference))
                self.assertLess(info['novel_bases'], 0)
                linker_seq = str(SeqIO.read(work / 'linker.fa', 'fasta').seq)
                self.assertEqual(linker_seq, orient(best))
                self.assertLess(len(linker_seq), len(reference))
                # Verify CGAT retained-seed + positive-graft invariant on both L and R
                retained = len(reference) - info['tip_trim_bp']
                if side == 'R':
                    self.assertEqual(info['alignment']['e1'], retained)
                    self.assertEqual(linker_seq[:retained], orient(reference)[:retained])
                    self.assertEqual(linker_seq[retained:], orient(graft))
                else:
                    self.assertEqual(info['alignment']['s1'], info['tip_trim_bp'] + 1)
                    self.assertEqual(linker_seq[-retained:], orient(reference)[info['tip_trim_bp']:])
                    self.assertEqual(linker_seq[:-retained], orient(graft))

    def test_complete_breakpoint_band_and_deterministic_selection(self):
        for side in 'LR':
            plans = [self.plan('z', 25000, side, length=12000), self.plan('b', 24950, side),
                     self.plan('a', 24960, side, length=12000), self.plan('outlier', 100, side, array=900)]
            for rows in (plans, plans[::-1]):
                winner = T._tandem_consensus(rows, set(), side)
                self.assertEqual(winner['read_id'], 'a')
                self.assertEqual(winner['cluster_supporting_read_ids'], ['a', 'b', 'z'])
                self.assertEqual(winner['tip_trim_bp'], 24960)

    @unittest.skipUnless(TOOLS and shutil.which('rg'), 'minimap2 and rg required')
    def test_round_zero_noisy_ont_tandem_publication_and_resume(self):
        from TandemTail import rc, seal
        core = 'C' + ''.join(random.Random(171).choices('ACGT', k=12000)) + 'C'
        reference = core + 'TTA' * 3443
        graft = 'TTA' * 250 + dna(10000, 199)
        best = core + graft + 'TTAGGG' * 120
        other = core + graft[:1000] + 'GACC' + graft[1004:] + 'TTAGGG' * 100
        for side, orient in (('R', str), ('L', rc)):
            with self.subTest(side=side), tempfile.TemporaryDirectory() as tmp:
                name = 'chr.' + side
                work = Path(tmp) / name
                work.mkdir()
                (work / 'ONT.reads.stat').touch()
                for filename in ('source.genome.fa', 'seed.fa'):
                    write_fasta(work / filename, [('chr', orient(reference))])
                write_fasta(work / 'telo.reads.fa', [('z', orient(best + 'C' * 17)), ('a', orient(other)),
                                                    ('noise', orient(core + dna(12000, 17)))])
                manager = S.DirectConnectionChecker(Path(tmp), [name], {name: work}, max_workers=1, motif='TTAGGG')
                result = manager.run_checks()[name]
                self.assertTrue(result['success'], result)
                check = work / 'direct.check'
                receipt = json.loads((check / 'telomere-check.json').read_text())
                info = receipt['connection_info']
                self.assertEqual(info, receipt['connection'])
                self.assertEqual(info['method'], 'isolated_tandem_replacement')
                self.assertEqual(info['support_tier'], 'multi_molecule')
                self.assertEqual(info['supporting_read_ids'], ['a', 'z'])
                self.assertEqual(info['tip_trim_bp'], 10329)
                self.assertEqual(info['leader_trim_bp'], 17)
                self.assertEqual(info['novel_bases'], len(best) - len(reference))
                plan = info['tandem_plan']
                self.assertEqual(plan['tip_trim_bp'], 10329)
                self.assertGreaterEqual(len(plan['unique_probes']), 5)
                self.assertEqual(plan['cluster_supporting_read_ids'], ['a', 'z'])
                self.assertEqual(plan['supporting_read_ids'], ['z'])
                self.assertEqual(plan['spanning_molecules'], 3)
                evidence = json.loads((check / 'tandem-alternatives.json').read_text())
                self.assertEqual(evidence['sha256'], seal(evidence['plans']))
                self.assertEqual(len({p['payload_sha256'] for p in evidence['plans']}), 2)
                self.assertEqual(str(SeqIO.read(work / 'linker.fa', 'fasta').seq), orient(best))
                self.assertIn('Connection Method: isolated_tandem_replacement', (work / 'linker.info').read_text())
                self.assertIn('Chromosome Sequence Retained At Join: No', (check / 'direct.check.log').read_text())
                resumed = S.extend_single_chr_end(name, work, Path(tmp), 10, 41, 1, 500,
                                                  max_rounds=0, motif='TTAGGG')
                self.assertEqual(resumed['connection_info'], info)
                disabled = S.check_single_chr_end(name, work, motif='TTAGGG', isolated_tandem=False)
                self.assertIn('Changed published telomere check contract', disabled['error'])

    def test_two_end_coordinate_liftover_and_no_internal_only_motif(self):
        from TelomereEvidence import tandem_target, verified_target_sequence
        from TandemTail import rc
        import random

        r = random.Random(125)
        c = "C" + "".join(r.choices("ACGT", k=11998)) + "C"
        m = "TTTAGGG"
        ref = c + "TA" * 1000
        read = c + "TA" * 1300 + m * 100
        for side in ("L", "R"):
            x, y = (ref, read) if side == "R" else (rc(ref), rc(read))
            a, b = (0, 0) if side == "R" else (len(x) - len(c), len(y) - len(c))
            aln = dict(
                end_type=side,
                identity=99,
                s1=a + 1,
                e1=a + len(c),
                s2=b + 1,
                e2=b + len(c),
                len1=len(c),
                len2=len(c),
            )
            item = tandem_target(x, y, aln, m, 500)
            self.assertIsNotNone(item)
            self.assertEqual(verified_target_sequence(item, x, y), y)
            self.assertIsNone(tandem_target(x, y, dict(aln, identity=89), m, 500))
        self.assertIsNone(
            tandem_target(
                ref, c + "TA" * 1400, dict(aln, end_type="R", s1=1, e1=12000, s2=1, e2=12000), m, 500
            )
        )

    @unittest.skipUnless(
        bool(shutil.which("minimap2")), "minimap2 required"
    )
    def test_inward_batch_lift_and_isolated_threshold(self):
        from TelomereTargets import TelomereTargets
        import json, random

        r = random.Random(171)
        core = "C" + "".join(r.choices("ACGT", k=12000)) + "C"
        m = "TTTAGGG"
        # Different copy lengths plus an interruption defeat the length-preserving strict path.
        ref = core + "TA" * 1000
        payload = "TA" * 250 + "".join(r.choices("ACGT", k=2300)) + m * 90
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            gen = root / "ref.fa"
            gen.write_text(">chr\n" + ref + "\n")
            pool = root / "reads.fa"
            for n in (1, 5):
                pool.write_text("".join(">mol%d\n%s\n" % (i, core[i:] + payload) for i in range(n)))
                for opt in (False, True) if n == 5 else (True,):
                    targets = TelomereTargets(
                        pool,
                        root / "index",
                        root / "search",
                        motif=m,
                        genome=gen,
                        chromosome="chr",
                        isolated_tandem=opt,
                    )
                    try:
                        work, result = targets.search(gen, "R")
                    finally:
                        targets.close()
                    plans = json.loads((work / "tandem-alternatives.json").read_text())["plans"]
                    self.assertEqual(len(plans), n)
                    if opt and n == 5:
                        self.assertEqual(result["method"], "isolated_tandem_replacement")
                        self.assertEqual(
                            Path(result["linker_file"]).read_text().splitlines()[1], core + payload
                        )
                    else:
                        self.assertIsNone(result)
                        self.assertTrue(all(plan['delivery'] == 'diagnostic_only' for plan in plans))


def _mutate_seq(seq, *, sub_rate=0.0, indel_rate=0.0, seed=1):
    rng = random.Random(seed)
    out = []
    for base in seq:
        r = rng.random()
        if r < indel_rate / 2:
            continue
        elif r < indel_rate:
            out.append(rng.choice('ACGT'))
            out.append(base)
        elif r < indel_rate + sub_rate:
            out.append(rng.choice([b for b in 'ACGT' if b != base]))
        else:
            out.append(base)
    return ''.join(out)


class Minimap2TelomereTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def test_preset_and_aligner_resolution(self):
        import os
        self.assertEqual(T.select_minimap2_preset('hifi'), 'map-hifi')
        self.assertEqual(T.select_minimap2_preset('ont'), 'map-ont')
        self.assertEqual(T.select_minimap2_preset('mixed'), 'map-ont')
        self.assertEqual(T.select_minimap2_preset('contig'), 'asm5')
        self.assertEqual(T.select_minimap2_preset(None), 'map-ont')
        self.assertEqual(T.select_minimap2_preset('ont', preset='asm20'), 'asm20')
        with self.assertRaises(ValueError):
            T.select_minimap2_preset('unknown_platform')
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop(T.TEL_ALIGNER_ENV, None)
            self.assertEqual(T.resolve_tel_aligner(), 'minimap2')
        with patch.dict(os.environ, {T.TEL_ALIGNER_ENV: 'nucmer'}):
            self.assertEqual(T.resolve_tel_aligner(), 'nucmer')
        with patch.dict(os.environ, {T.TEL_ALIGNER_ENV: 'bogus'}):
            with self.assertRaisesRegex(ValueError, 'Unsupported telomere aligner'):
                T.resolve_tel_aligner()

    def test_paf_to_coords_forward_reverse_lifting_and_validation(self):
        paf = self.root / 'sample.paf'
        coords = self.root / 'sample.coords'
        paf.write_text(
            'tel_000000000001\t12000\t100\t11100\t+\tchromosome\t20000\t500\t11500\t10890\t11000\t60\n'
            'tel_000000000002\t12000\t200\t11200\t-\tchromosome\t20000\t1000\t12000\t10500\t11000\t60\n'
        )
        T.paf_to_coords(paf, coords, offset=30000, window_len=20000, full_ref_len=50000)
        rows = [line.split('\t') for line in coords.read_text().splitlines()]
        self.assertEqual(len(rows), 2)
        # Forward strand lifted by offset=30000, 1-based inclusive
        self.assertEqual(rows[0][:6], ['30501', '41500', '101', '11100', '11000', '11000'])
        self.assertEqual(rows[0][6:9], ['99.00', '50000', '12000'])
        self.assertEqual(rows[0][11:13], ['chromosome', 'tel_000000000001'])
        # Reverse strand preserves show-coords s2 > e2 convention
        self.assertEqual(rows[1][:6], ['31001', '42000', '11200', '201', '11000', '11000'])
        self.assertEqual(rows[1][6:9], ['95.45', '50000', '12000'])
        self.assertEqual(rows[1][11:13], ['chromosome', 'tel_000000000002'])
        # Reject window length mismatch
        with self.assertRaisesRegex(ValueError, 'window PAF target length'):
            T.paf_to_coords(paf, coords, offset=30000, window_len=19999, full_ref_len=50000)
        # Reject malformed PAF line
        bad = self.root / 'bad.paf'
        bad.write_text('too\tfew\tcols\n')
        with self.assertRaisesRegex(ValueError, 'Malformed PAF'):
            T.paf_to_coords(bad, coords)

    @unittest.skipUnless(TOOLS, 'minimap2 required')
    def test_hifi_and_ont_real_minimap2_both_ends_and_window_lifting(self):
        ref = dna(60000, 311)
        ref_fa = write_fasta(self.root / 'chr.fa', [('chr', ref)])
        for read_type, expected_preset, sub_rate, indel_rate in (
            ('hifi', 'map-hifi', 0.002, 0.002),
            ('ont', 'map-ont', 0.04, 0.03),
        ):
            for end in ('L', 'R'):
                with self.subTest(read_type=read_type, end=end):
                    tag = f'{read_type}-{end}'
                    tail = ('CCCTAAA' * 60 + dna(400, 41)) if end == 'L' else (dna(400, 42) + 'TTTAGGG' * 60)
                    anchor = ref[:12500] if end == 'L' else ref[-12500:]
                    # Keep 400 bp at the splice boundary exact so junction projection & unique anchors are clean,
                    # and introduce realistic HiFi/ONT noise across the body of the overlap.
                    if end == 'L':
                        r1_body = anchor[:400] + _mutate_seq(anchor[400:], sub_rate=sub_rate, indel_rate=indel_rate, seed=11)
                        r2_body = anchor[:400] + _mutate_seq(anchor[400:-500], sub_rate=sub_rate, indel_rate=indel_rate, seed=12)
                        reads = [('r1', tail + r1_body), ('r2', tail + r2_body)]
                    else:
                        r1_body = _mutate_seq(anchor[:-400], sub_rate=sub_rate, indel_rate=indel_rate, seed=13) + anchor[-400:]
                        r2_body = _mutate_seq(anchor[500:-400], sub_rate=sub_rate, indel_rate=indel_rate, seed=14) + anchor[-400:]
                        reads = [('r1', r1_body + tail), ('r2', r2_body + tail)]
                    pool = write_fasta(self.root / f'{tag}.fa', reads)
                    t = T.TelomereTargets(pool, self.root / 'idx', self.root / f'win-{tag}', read_type=read_type)
                    self.addCleanup(t.close)
                    root, hit = t.search(ref_fa, end)
                    self.assertIsNotNone(hit, f'Expected connection for {tag}')
                    self.assertEqual(hit['diagnostics']['aligner'], 'minimap2')
                    self.assertEqual(hit['diagnostics']['aligner_preset'], expected_preset)
                    self.assertEqual(hit['diagnostics']['read_type'], read_type)
                    self.assertGreaterEqual(hit['diagnostics']['cropped_records'], 2)
                    receipt = json.loads((root / 'batch-000001' / 'minimap2.json').read_text())
                    self.assertEqual(receipt['contract']['aligner'], 'minimap2')
                    self.assertEqual(receipt['contract']['preset'], expected_preset)
                    self.assertIn('-x', receipt['command'])
                    self.assertEqual(receipt['command'][receipt['command'].index('-x') + 1], expected_preset)
                    self.assertTrue(receipt['contract']['tools']['minimap2']['version'])
                    linked = str(SeqIO.read(hit['linker_file'], 'fasta').seq)
                    expected_linked = (tail + ref) if end == 'L' else (ref + tail)
                    self.assertEqual(linked, expected_linked)
                    # Compare against unwindowed full-reference run
                    t_full = T.TelomereTargets(pool, self.root / 'idx', self.root / f'full-{tag}', read_type=read_type)
                    self.addCleanup(t_full.close)
                    with patch.object(T, 'terminal_window', side_effect=lambda n, *a: (0, n)):
                        _, hit_full = t_full.search(ref_fa, end)
                    self.assertIsNotNone(hit_full)
                    self.assertEqual(hit['read_id'], hit_full['read_id'])
                    self.assertEqual(hit['alignment'], hit_full['alignment'])

    @unittest.skipUnless(TOOLS, 'minimap2 required')
    def test_reverse_complement_reads_rejected_as_inverted_and_secondary_duplication_retained(self):
        # 1. Reverse-complement reads alone must produce s2 > e2 and reject as inverted_alignment
        ref = dna(22000, 501)
        ref_fa = write_fasta(self.root / 'rc_ref.fa', [('chr', ref)])
        tail = dna(400, 502) + 'TTTAGGG' * 60
        fwd = ref[-12000:] + tail
        rev = fwd.translate(T._RC)[::-1]
        # Seed index requires forward k-mers to trigger alignment; include a tiny forward decoy + main inverted block
        pool = write_fasta(self.root / 'rc_pool.fa', [('inv1', rev + ref[:100]), ('inv2', rev + ref[:100])])
        t = T.TelomereTargets(pool, self.root / 'idx', self.root / 'rc-align', read_type='hifi')
        self.addCleanup(t.close)
        root, hit = t.search(ref_fa, 'R')
        self.assertIsNone(hit)
        diag = json.loads((root / 'connection-diagnostics.json').read_text())
        self.assertGreaterEqual(diag['rejection_counts'].get('inverted_alignment', 0), 2)

        # 2. Subtelomeric segmental duplication: internal copy matches slightly better (primary),
        #    terminal copy (secondary) must NOT be dropped when aligning against full reference.
        dup2 = dna(12000, 610)
        dup2_term = _mutate_seq(dup2[:-800], sub_rate=0.003, seed=611) + dup2[-800:]
        ref_dup2 = dna(6000, 612) + dup2 + dna(10000, 613) + dup2_term
        dup2_fa = write_fasta(self.root / 'dup2_ref.fa', [('chr', ref_dup2)])
        pool_dup = write_fasta(self.root / 'dup_pool.fa', [('d1', dup2 + tail)])
        t_dup = T.TelomereTargets(pool_dup, self.root / 'idx', self.root / 'dup-align', read_type='hifi', motif='TTTAGGG')
        self.addCleanup(t_dup.close)
        root_dup, _ = t_dup.search(dup2_fa, 'R')
        coords_lines = (root_dup / 'batch-000001' / 'alignment.coords').read_text().splitlines()
        self.assertGreaterEqual(len(coords_lines), 2, 'Secondary terminal alignment must be retained')

    @unittest.skipUnless(TOOLS, 'minimap2 required')
    def test_workspace_read_type_auto_detection_selects_expected_preset(self):
        ref = dna(16000, 701)
        tail = dna(400, 702) + 'TTTAGGG' * 60
        for label, stat_files, expected_rt, expected_preset in (
            ('hifi-only', ('HiFi.reads.stat',), 'hifi', 'map-hifi'),
            ('ont-only', ('ONT.reads.stat',), 'ont', 'map-ont'),
            ('mixed', ('HiFi.reads.stat', 'ONT.reads.stat'), 'mixed', 'map-ont'),
        ):
            with self.subTest(label=label):
                work = self.root / label / 'chr.R'
                work.mkdir(parents=True)
                for sf in stat_files:
                    (work / sf).write_text('SeedLength 10000\nMaxLength 20000\n')
                seed = write_fasta(work / 'seed.fa', [('chr', ref)])
                pool = write_fasta(work / 'telo.reads.fa', [('r1', ref[-12000:] + tail), ('r2', ref[-11000:] + tail)])
                checker = S.TelomereExtensionChecker(
                    edge=500, cache_directory=work / 'telomere-alignments',
                    shared_directory=work.parent / '.cache',
                )
                self.addCleanup(checker.close)
                res = checker.check_with_telo_reads(seed, pool, work / 'direct.check', 'R', 0)
                self.assertIsNotNone(res)
                self.assertEqual(checker.last_diagnostics['aligner'], 'minimap2')
                self.assertEqual(checker.last_diagnostics['read_type'], expected_rt)
                self.assertEqual(checker.last_diagnostics['aligner_preset'], expected_preset)

    @unittest.skipUnless(MUMMER_TOOLS, 'MUMmer required for explicit nucmer fallback test')
    def test_explicit_nucmer_fallback_via_env_and_arg(self):
        import os
        ref = dna(16000, 801)
        tail = dna(400, 802) + 'TTTAGGG' * 60
        ref_fa = write_fasta(self.root / 'nref.fa', [('chr', ref)])
        pool = write_fasta(self.root / 'npool.fa', [('r1', ref[-12000:] + tail), ('r2', ref[-11000:] + tail)])
        with patch.dict(os.environ, {T.TEL_ALIGNER_ENV: 'nucmer'}):
            t = T.TelomereTargets(pool, self.root / 'idx', self.root / 'nucmer-align')
            self.addCleanup(t.close)
            root, hit = t.search(ref_fa, 'R')
        self.assertIsNotNone(hit)
        self.assertEqual(hit['diagnostics']['aligner'], 'nucmer')
        self.assertIsNone(hit['diagnostics']['aligner_preset'])
        self.assertIn('nucmer', hit['diagnostics']['aligner_tools'])
        self.assertTrue((root / 'batch-000001' / 'nucmer.json').is_file())
        self.assertTrue((root / 'batch-000001' / 'delta-filter.json').is_file())
        self.assertTrue((root / 'batch-000001' / 'coords.json').is_file())
        self.assertFalse((root / 'batch-000001' / 'minimap2.json').exists())

    @unittest.skipUnless(TOOLS, 'minimap2 required')
    def test_align_batch_cli_supports_minimap2_contract(self):
        ref = dna(16000, 901)
        win_ref = ref[4000:]
        batch_dir = self.root / 'cli-batch'
        batch_dir.mkdir()
        full_fa = write_fasta(batch_dir / 'chromosome.fa', [('chromosome', ref)])
        win_fa = write_fasta(batch_dir / 'terminal.fa', [('chromosome', win_ref)])
        pool_fa = write_fasta(batch_dir / 'candidates.fa', [('tel_000000000001', ref[-11000:] + dna(300, 902))])
        aligner = T.Minimap2TelomereAligner(batch_dir, 500, preset='map-hifi', read_type='hifi', threads=1)
        spec = [aligner.tools, aligner.contract, ['-t', '1'],
                str(batch_dir), str(win_fa), str(pool_fa), str(full_fa), 4000, len(win_ref), len(ref)]
        res = subprocess.run([sys.executable, T.__file__, 'align-batch', json.dumps(spec)],
                             capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertTrue((batch_dir / 'minimap2.json').is_file())
        self.assertTrue((batch_dir / 'coords.json').is_file())
        fields = (batch_dir / 'alignment.coords').read_text().strip().split('\t')
        self.assertEqual(len(fields), 13)
        self.assertEqual(int(fields[0]), 5001)
        self.assertEqual(int(fields[1]), 16000)
        self.assertEqual(int(fields[7]), 16000)

    @unittest.skipUnless(TOOLS, 'minimap2 required')
    def test_connection_checker_minimap2_presets_strict_cache_and_linking(self):
        ref = dna(16000, 951)
        tail_r = dna(400, 952) + 'TTTAGGG' * 60
        tail_l = 'CCCTAAA' * 60 + dna(400, 953)
        ref_fa = write_fasta(self.root / 'cc_ref.fa', [('chr', ref)])
        qry_r = write_fasta(self.root / 'cc_qry_r.fa', [('ctg_r', ref[-12000:] + tail_r)])
        qry_l = write_fasta(self.root / 'cc_qry_l.fa', [('ctg_l', tail_l + ref[:12000])])
        # Contig-vs-contig uses asm5
        checker_ctg = S.ConnectionChecker(edge=500, min_alignment_length=10000, strict_tools=True,
                                          cache_directory=self.root / 'cc-cache', read_type='contig')
        self.assertEqual(checker_ctg.preset, 'asm5')
        aln_r = checker_ctg.check_connection(ref_fa, qry_r, self.root / 'cc-out-r', 'R')
        self.assertIsNotNone(aln_r)
        self.assertEqual(aln_r['qry_id'], 'ctg_r')
        out_r = self.root / 'linked_r.fa'
        self.assertTrue(checker_ctg.create_linked_sequence(ref_fa, qry_r, aln_r, 'R', out_r))
        self.assertEqual(str(SeqIO.read(out_r, 'fasta').seq), ref + tail_r)
        aln_l = checker_ctg.check_connection(ref_fa, qry_l, self.root / 'cc-out-l', 'L')
        self.assertIsNotNone(aln_l)
        out_l = self.root / 'linked_l.fa'
        self.assertTrue(checker_ctg.create_linked_sequence(ref_fa, qry_l, aln_l, 'L', out_l))
        self.assertEqual(str(SeqIO.read(out_l, 'fasta').seq), tail_l + ref)
        # Non-strict mode on noisy ONT read uses map-ont
        ont_body = _mutate_seq(ref[-12000:-300], sub_rate=0.04, indel_rate=0.03, seed=955) + ref[-300:]
        qry_ont = write_fasta(self.root / 'cc_qry_ont.fa', [('ont_r', ont_body + tail_r)])
        checker_ont = S.ConnectionChecker(edge=500, min_alignment_length=10000, read_type='ont')
        self.assertEqual(checker_ont.preset, 'map-ont')
        aln_ont = checker_ont.check_connection(ref_fa, qry_ont, self.root / 'cc-ont-out', 'R')
        self.assertIsNotNone(aln_ont)
        self.assertEqual(aln_ont['qry_id'], 'ont_r')

    @unittest.skipUnless(TOOLS, 'minimap2 required')
    def test_minimap2_telomere_aligner_defaults_preset_from_read_type(self):
        # P2-3: direct callers passing read_type='hifi' without preset=None must resolve map-hifi.
        hifi_aligner = T.Minimap2TelomereAligner(self.root / 'p2_3_hifi', 500, read_type='hifi')
        self.assertEqual(hifi_aligner.preset, 'map-hifi')
        default_aligner = T.Minimap2TelomereAligner(self.root / 'p2_3_default', 500)
        self.assertEqual(default_aligner.preset, 'map-ont')
