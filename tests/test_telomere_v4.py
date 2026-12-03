"""V4 gates are shared by both extension directions; no dataset names in policy."""
import csv
import json
import random
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace as NS
from unittest.mock import patch

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
BIN=Path(__file__).resolve().parents[1]/'bin'
sys.path.insert(0,str(BIN))
from ExtensionConsensus import anchored_consensus
import GapFillerClass  # legacy modules initialize in this order
from FindExtensionContigs import FindExtensionContigs
from FamilyTelomere import run_telomere
from ExtensionFamilies import AttemptResult
from TelSeekerPart2 import finalize_chr_end_result
from TelomereTargets import (_eligible, _support, candidate_rank, locus_probes, unique_on_chromosome,
                             chain_probes, query_seeds, TelomereTargets, publish_check)
from TelomereEvidence import relaxed_witness, terminal_array
import test_family_telomere as family_fixture


def dna(n, seed=132):return ''.join(random.Random(seed).choices('ACGT',k=n))


class V4Tests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup);self.root=Path(tmp.name)

    def test_split_chain_and_wrong_locus(self):
        ref=dna(18000);tip='CCCTAAA'*90+dna(1600,2);seq=tip+ref[:14000]
        def block(lo,hi,q,name='a',ref_id='chr'):
            return dict(s1=lo+1,e1=hi,s2=q+1,e2=q+hi-lo,identity=99.6,len1=hi-lo,len2=hi-lo,
                        qry_len=len(seq),ref_len=len(ref),ref_id=ref_id,qry_id=name,end_type='L')
        a=block(0,11000,len(tip));b=block(11000,14000,len(tip)+11000);keys=query_seeds(ref)
        def eligible(blocks):return _eligible(a,ref,seq,keys,500,10000,80,motif='TTTAGGG',blocks=blocks)
        self.assertIsNone(eligible([a])[0]);self.assertIsNone(eligible([a,dict(b,ref_id='other')])[0]);self.assertIsNone(eligible([a,dict(b,s2=b['e2'],e2=b['s2'])])[0]);item,_=eligible([a,b]);self.assertTrue(item['relaxed']);self.assertTrue(item['inward_chain']);self.assertTrue(all(chain_probes(item,seq,ref)))
        # A cluster still needs a genome-unique strand-independent placement and an independent distal witness.
        probes=locus_probes(item,seq,ref,50)[:1]; genome=self.root/'genome.fa';genome.write_text('>chr\n'+ref+'\n');self.assertEqual(unique_on_chromosome(genome,'chr',probes),set(probes));genome.write_text('>chr\n'+ref+'\n>other\n'+str(Seq(probes[0]).reverse_complement())+'\n');self.assertFalse(unique_on_chromosome(genome,'chr',probes));item.update(anchors=1,read_id='a');other=dict(item,read_id='b');self.assertFalse(_support(item,item,distal=lambda *_:True)); self.assertFalse(_support(item,other,distal=lambda *_:None));self.assertTrue(_support(item,other,distal=lambda *_:{'distal_landmarks':probes}));self.assertGreater(candidate_rank(dict(item,digest='z')),candidate_rank(dict(item,relaxed=False,digest='z')))
        self.assertTrue(relaxed_witness([(tip[690:721],len(tip)-690),(tip[1300:1331],len(tip)-1300)],tip));self.assertFalse(relaxed_witness([(tip[690:721],len(tip)-690)],tip))

    def test_oriented_array_and_unsupported_leader_publication(self):
        for side,unit in [('L','CCCTAAA'),('R','TTTAGGG')]:
            with self.subTest(side=side):
                dest=self.root/side;dest.mkdir();seed=dna(12500);seq=dna(330,5);leader='A'*37
                tail=leader+unit*100+seq if side=='L' else seq+unit*100+leader
                self.assertEqual(terminal_array(tail,side,'TTTAGGG')['distal_offset'],37)
                self.assertIsNone(terminal_array(dna(3000),side,'TTTAGGG'))
                def donor(t):return t+seed if side=='L' else seed+t
                # Separate physical read IDs, different distal leaders.
                other=tail[37:] if side=='L' else tail[:-37];pool=dest/'pool.fa';pool.write_text('>a\n'+donor(tail)+'\n>b\n'+donor(other)+'\n');target=dest/'seed.fa';target.write_text('>chr\n'+seed+'\n');t=TelomereTargets(pool,dest/'idx',dest/'align',motif='TTTAGGG');self.addCleanup(t.close)
                res=publish_check(t,target,side,dest/'direct.check',0);self.assertIsNotNone(res);self.assertEqual(res['read_id'],'a');self.assertEqual(res['diagnostics']['leader_trim_bp'],37);self.assertEqual(Path(res['linker_file']).read_text().splitlines()[1],donor(other))

    def test_positive_runner_up_and_consensus(self):
        for side in ('left','right'):
            with self.subTest(side=side):
                seed=dna(3000);base=NS(flag=side,tag='test',name='seed',edge=500);o=FindExtensionContigs.__new__(FindExtensionContigs);o.extensionReads=NS(roundInput=NS(elongation=NS(roundDir=str(self.root),base=base),inputSeedSequence=SeqRecord(Seq(seed),id='seed'),inputSeq='seed.fa'));o.strict_tools=True;o.selectContigNote='';o.extensionContigID=[];o.extensionContigs=str(self.root/'contigs.fa');Path(o.extensionContigs).write_text('>bad\n'+dna(2010)+'\n>good\n'+dna(2020)+'\n');o.extensionSequence=str(self.root/'out.fa');o.FuzzyAln=[]
                def row(a,b,c,d,n,identity,name):return '\t'.join(map(str,[a,b,c,d,2000,2000,identity,3000,n,0,0,'seed',name]))+'\n'
                rows=[row(1,2990,1,2000,2010,100,'bad'),row(1,3000,1,2000,2020,99,'good')] if side=='left' else [row(11,2010,11,2010,2010,100,'bad'),row(1,2000,21,2020,2020,99,'good')];coords=self.root/'coords';coords.write_text(''.join(rows));
                with patch('GapFillerClass.mummer',return_value=str(coords)):o.selectContig()
                self.assertEqual(o.extensionContigID,['good']);self.assertEqual(o.extensionLength,20)
                tip=dna(500,777);s=tip+seed if side=='right' else seed+tip;strand=lambda z:str(Seq(z).reverse_complement());expected=anchored_consensus(seed,[('a',s),('b',strand(s))],side=='right');self.assertEqual(expected,(tip,['a','b']));self.assertIsNone(anchored_consensus(seed,[('a',s),('a',s)],side=='right'));self.assertIsNone(anchored_consensus('A'*3000,[('a',s),('b',s)],side=='right'))

    def test_defer_single_until_family_exhaustion(self):
        for extension in (False,True):
            case=family_fixture.TelomereFamilyTests();case.setUp();self.addCleanup(case.doCleanups);item=case.extender(rounds=1);item.motif='TTTAGGG';seed=dna(14000);item.seed_file.write_text('>seed\n'+seed+'\n');pool=item.telo_reads_file;pool.write_text('>best\n'+seed+dna(400,5)+'TTTAGGG'*100+'\n>other\n'+seed+dna(400,10)+'TTTAGGG'*100+'\n');t=TelomereTargets(pool,case.root/'idx',case.root/'align',motif=item.motif);self.addCleanup(t.close);self.assertIsNone(publish_check(t,item.seed_file,'R',case.root/'direct.check',0));item._check_connection=case.connect
            result=run_telomere(item,extend=case.growth if extension else lambda *_:AttemptResult(stop_reason='no_extension_contigs'))
            self.assertTrue(result['success']);self.assertEqual(result['stop_reason'],'telomere_connected' if extension else 'direct_single_best')
            if not extension:
                info=result['connection_info'];self.assertEqual((info['read_id'],info['support_tier']),('best','single_molecule_best'));self.assertTrue(finalize_chr_end_result('chr.R',case.root,result));self.assertIn('Support Tier: single_molecule_best',(case.root/'linker.info').read_text());self.assertEqual(json.loads((item.extension_dir/'telomere-result.json').read_text())['result']['method'],'direct_single_best')

    def test_split_decision_through_search_and_publication(self):
        """Hold the mapper blocks fixed; exercise index, chain, assignment and publication."""
        seed = dna(17000)
        outer = dna(1800, 3)
        for count, decoy, expected in [(2, False, True), (1, False, False), (2, True, False)]:
            with self.subTest(count=count, decoy=decoy):
                directory = self.root / f'{count}-{decoy}'
                directory.mkdir()
                reference = directory / 'seed.fa'
                reference.write_text('>chr\n' + seed + '\n')
                genome = directory / 'genome.fa'
                genome.write_text(reference.read_text() + ('>other\n' + seed[11000:] + '\n' if decoy else ''))
                prefix = ('A' * 37 + 'CCCTAAA' * 120 + outer, 'CCCTAAA' * 90 + outer)
                pool = directory / 'reads.fa'
                pool.write_text(''.join(f'>r{i}\n{prefix[i]}{seed[:14500]}\n' for i in range(count)))
                targets = TelomereTargets(pool, directory/'index', directory/'work', motif='TTTAGGG',
                                          genome=genome, chromosome='chr')
                self.addCleanup(targets.close)

                def fixed_stage(work, name, argv, inputs, output, **unused):
                    if name != 'coords':
                        output.write_text('')
                        return
                    records = []
                    for rec in SeqIO.parse(work/'candidates.fa', 'fasta'):
                        offset = len(rec.seq) - 14500
                        for lo, hi in ((0, 11000), (11000, 14500)):
                            records.append((lo + 1, hi, offset + lo + 1, offset + hi,
                                            hi-lo, hi-lo, 99.9, len(seed), len(rec.seq), 0, 0,
                                            'chromosome', rec.id))
                    output.write_text(''.join('\t'.join(map(str,row))+'\n' for row in records))

                with patch.object(targets.aligner, '_stage', side_effect=fixed_stage):
                    result = publish_check(targets, reference, 'L', directory/'direct.check', 0)
                self.assertEqual(bool(result), expected)
                support = json.loads((directory/'direct.check/connection-support.json').read_text())
                self.assertIsNone(support['deferred_clean_candidate'])
                if expected:
                    self.assertEqual(result['support_count_lower_bound'], 2)
                    self.assertTrue(result['diagnostics']['chain_loci'])
                    self.assertEqual(result['diagnostics']['leader_trim_bp'], 37)
                    self.assertTrue(Path(result['linker_file']).read_text().splitlines()[1].startswith('CCCTAAA'))

    def test_single_tier_survives_csv_serialization(self):
        from TelSeeker import TelSeeker
        driver = TelSeeker.__new__(TelSeeker)
        metadata = self.root/'linker.info'
        metadata.write_text('Connection Method: direct_single_best\nSupport Tier: single_molecule_best\nConnected Read: r\n')
        info = driver._parse_linker_info(metadata)
        driver._write_results_csv([dict(info, chr_end='chr.R', extended='yes')], self.root/'jobs.csv')
        with (self.root/'jobs.csv').open() as f:
            row, = csv.DictReader(f)
        self.assertEqual((row['Connection_type'], row['Support_tier'], row['Round_num']),
                         ('direct_single_best', 'single_molecule_best', '0'))
