"""Tiny command/stream parity fixtures. Never run a native assembler."""
import gzip
import json
import os
import random
from pathlib import Path
import socketserver
import subprocess
import sys
import tempfile
import threading
import multiprocessing
import unittest
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace as NS
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import FamilyTools as tools
from ResourceLeaseClient import BrokerClient, BrokerUnavailableError, request, round_threads
import GapFillerClass  # legacy modules expect this import order
from FindExtensionContigs import FindExtensionContigs, hifiasm_peak_bytes
import FindExtensionReads as reads
from AutoGapfillerPart3 import JobExecutor
import TelSeekerPart2 as tel


class Broker(socketserver.UnixStreamServer):
    """One burst slot, separate CPU-only slot; verify identity at the wire."""
    def __init__(self, path):
        server = self
        class Handler(socketserver.StreamRequestHandler):
            def handle(self):
                msg = json.loads(self.rfile.readline())
                reply = server.dispatch(msg)
                self.wfile.write(json.dumps(reply).encode()+b'\n')
        super().__init__(str(path), Handler)
        self.events = []
        self.live = {}
        self.deny = None
        self.started_event = threading.Event()
        self.queued_event = threading.Event()

    def dispatch(self, msg):
        op = msg['op']
        assert msg.pop('token') == 'test-only'
        if op == self.deny:
            return dict(status='denied', reason='draining')
        if op == 'request':
            assert msg['scope'] == 'test:run'
            assert msg['peak_bytes'] > 0
            if msg['peak_bytes'] + sum(row['peak_bytes'] for row in self.live.values()) > 24 << 30:
                self.queued_event.set()
                return dict(status='queued', retry_after=.02)
            lease = str(len(self.events))
            self.live[lease] = msg
            self.events.append((op, msg))
            return dict(status='grant', lease_id=lease, cpu=msg['min_cpu'], peak_bytes=msg['peak_bytes'])
        if op == 'started':
            assert os.getpgid(msg['pid']) == msg['pgid'] == msg['pid']
            assert Path(f"/proc/{msg['pid']}/stat").read_text().rsplit(')', 1)[1].split()[19] == msg['start_ticks']
            self.live[msg['lease_id']]['pid'] = msg['pid']
            self.started_event.set()
        if op == 'finished':
            row = self.live.pop(msg['lease_id'])
            if 'pid' in row:
                try:
                    os.killpg(row['pid'], 0)
                except ProcessLookupError:
                    pass
                else:
                    raise AssertionError('finished before group exit')
        self.events.append((op, msg))
        return dict(status='ok')


class GrantTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        path = self.root/'broker'
        self.server = Broker(path)
        thread = threading.Thread(target=self.server.serve_forever, kwargs=dict(poll_interval=.01)); thread.start()
        self.addCleanup(self.server.server_close); self.addCleanup(thread.join); self.addCleanup(self.server.shutdown)
        env = patch.dict(os.environ, CGAT_RESOURCE_BROKER=str(path), CGAT_RESOURCE_TOKEN='test-only', CGAT_RESOURCE_SCOPE='test:run')
        env.start(); self.addCleanup(env.stop)
        self.client = BrokerClient.from_env()

    def test_admission_failure_never_executes(self):
        self.assertIsNone(BrokerClient.from_env({}))
        with self.assertRaises(BrokerUnavailableError):
            BrokerClient.from_env({'CGAT_RESOURCE_BROKER': ''})
        for deny in ['request', 'started']:
            self.server.deny = deny
            with self.assertRaises(BrokerUnavailableError):
                self.client.run_supervised(['touch', self.root/'ran'], req_dict=request('hifiasm','attempt',2,6<<30))
        self.assertFalse((self.root/'ran').exists())
        os.unlink(self.client.path)
        with self.assertRaises(BrokerUnavailableError):
            self.client.acquire(request('hifiasm','retry',2,6<<30))

    def test_failure_timeout_and_orphan_group_reap(self):
        for suffix, timeout, expected in [('exit 3', None, 3), ('sleep 60', .4, None)]:
            cmd = ['bash','-c',f'sleep 60 & echo $! > {self.root}/descendant; {suffix}']
            if timeout:
                with self.assertRaises(subprocess.TimeoutExpired):
                    self.client.run_supervised(cmd, req_dict=request('hifiasm','retry',3), timeout=timeout)
            else:
                code, _ = self.client.run_supervised(cmd, req_dict=request('hifiasm','first',3))
                self.assertEqual(code, expected)
            self.assertFalse(Path('/proc', (self.root/'descendant').read_text().strip()).exists())
            self.assertFalse(self.server.live)
            self.assertEqual(self.server.events[-1][1]['exit_status'], 'error')

    def test_success_waits_for_adopted_writer(self):
        marker = self.root/'complete'
        code, _ = self.client.run_supervised(['bash','-c',f'(sleep .2; touch {marker}) &'],
                                             req_dict=request('scan','trailing-writer',1))
        self.assertEqual(code,0)
        self.assertTrue(marker.is_file())

    def test_hifiasm_modes_serialize_while_independent_scan_finishes(self):
        # The actual hifiasm method must launch ONLY this fixture, including retries.
        native = self.root/'hifiasm'
        native.write_text('''#!/usr/bin/env python3
import os, sys, pathlib, time
out=pathlib.Path(sys.argv[sys.argv.index('-o')+1])
assert sys.argv[sys.argv.index('-t')+1] == os.environ['OMP_NUM_THREADS']
assert '--version' not in sys.argv
out.with_suffix('.args').write_text(' '.join(sys.argv))
if out.parent.parent.name == 'hifi':
    for _ in range(500):
        if (out.parents[2]/'scan-done').exists(): break
        time.sleep(.02)
    else: sys.exit(2)
pathlib.Path(str(out)+'.p_ctg.gfa').write_text('S\\tfixture\\tACGT\\n')
'''); native.chmod(0o755)
        fa = self.root/'input.fa'; fa.write_text('>r\nATGC\n')
        ont = self.root/'ont.fa'; ont.write_text('>q\nACGTACGT\n')
        def assemble(mode):
            obj = FindExtensionContigs.__new__(FindExtensionContigs)
            obj.data_type, obj.strict_tools = mode, True
            obj.extensionReads = NS(roundInput=NS(elongation=NS(roundDir=str(self.root/mode),base=NS(thread=4))))
            obj.prepareHifiasmReads = lambda: str(fa)
            obj.prepareONTHifiasmReads = lambda: str(ont)
            obj.hifiasm()
            obj.hifiasm()  # valid cached FASTA: no assembler invocation or lease
            self.assertIn('>fixture', Path(obj.hifiasmResult).read_text())
            return obj.hifiasmCommand
        with patch.dict(os.environ, PATH=str(self.root)+':'+os.environ['PATH']), ThreadPoolExecutor(3) as pool:
            first = pool.submit(assemble, 'hifi')
            self.assertTrue(self.server.started_event.wait(10))
            second = pool.submit(assemble, 'ont')
            self.assertTrue(self.server.queued_event.wait(5))
            self.assertFalse(first.done())
            code, _ = self.client.run_supervised(['touch',self.root/'scan-done'], req_dict=request('scan','other gap',1))
            self.assertEqual(code, 0)
            self.assertNotIn('--ont', first.result()); self.assertIn('--ont', second.result())
            with patch.dict(os.environ, DEGAP_ELASTIC_HIFIASM='1'):
                self.assertIn('--ul', assemble('mixed'))
            self.assertIn(' -t 1 ',(self.root/'mixed/hifiasm/PotentialExtensionContig.args').read_text())
        stages = [r for op,r in self.server.events if op=='request']
        self.assertEqual([r['stage'] for r in stages], ['hifiasm','scan','hifiasm','hifiasm'])
        self.assertEqual(stages[-1]['peak_bytes'], hifiasm_peak_bytes([fa,ont]))
        self.assertGreater(stages[-1]['peak_bytes'], stages[0]['peak_bytes'])
        self.assertEqual([r['min_cpu'] for r in stages], [4,1,4,1])
        self.assertFalse(self.server.live)

    def test_broker_loss_during_command_kills_owned_group(self):
        with ThreadPoolExecutor(1) as pool:
            future = pool.submit(self.client.run_supervised, ['sleep', '60'],
                                 req_dict=request('hifiasm','in-flight',1,6<<30))
            self.assertTrue(self.server.started_event.wait(5))
            pid = self.server.events[-1][1]['pid']
            os.unlink(self.client.path)
            with self.assertRaises(BrokerUnavailableError):
                future.result(timeout=8)
            self.assertFalse(Path(f'/proc/{pid}').exists())
            self.assertFalse(any(op == 'finished' for op, _ in self.server.events))

    def test_target_batch_uses_one_cpu_and_same_native_receipts(self):
        from TelomereTargets import _admit_alignment
        from FamilyOverlap import MummerOverlap
        directory = self.root/'batch'; directory.mkdir()
        names = ('nucmer','delta-filter','show-coords')
        # All three paths are explicit fixture executables, never PATH lookups.
        cmds = {}
        for name, body in zip(names, ['while [ "$1" != -p ]; do shift; done; echo delta > "$2.delta"',
                                      'cat "$2"', 'echo coords']):
            fake = self.root/name
            fake.write_text('#!/bin/sh\n'+body+'\n'); fake.chmod(0o755)
            cmds[name] = str(fake)
        aligner = MummerOverlap(directory, 1, tools=cmds)
        ref = directory/'reference.fa'; ref.write_text('>ref\nACGT\n')
        args = aligner, [], directory, ref, ref, ref, 0, 4, 4
        _admit_alignment(*args)
        first = {p.name:p.read_bytes() for p in directory.glob('*.json')}
        self.assertEqual(len(first),3)
        with patch.dict(os.environ, {}, clear=True):
            _admit_alignment(*args)
        self.assertEqual(first,{p.name:p.read_bytes() for p in directory.glob('*.json')})
        grants = [r for op,r in self.server.events if op=='request']
        self.assertEqual([(r['stage'],r['desired_cpu']) for r in grants],[('tel-alignment',1)])

    def test_gap_and_endpoint_launch_boundaries(self):
        executor = JobExecutor.__new__(JobExecutor)
        executor.runtime_dir, executor.total_cpu, executor.workers = str(self.root), 16, 4
        with patch.dict(os.environ, executor._worker_env()):
            for remaining, expected in [(6,4),(4,4),(3,5),(2,8),(1,16)]:
                executor._publish_remaining(remaining)
                self.assertEqual(round_threads(4), expected)
                self.assertLessEqual(expected*min(remaining,4),16)
        remaining = tel.Value('i',7)
        with patch.object(tel, '_stage_grant', (remaining,5,20)):
            actual = [tel._run_end(lambda:tel._current_threads(1), ()) for _ in range(7)]
        self.assertEqual(actual, [4,4,4,5,6,10,20])
        self.assertEqual(tel._map_ends(lambda:tel._current_threads(1), [()], 5,20), [20])
        self.assertIsNone(tel._stage_grant)


class HookedExecutor(JobExecutor):
    def _run_single_job(self, job_info):
        Path(job_info['job']['job_dir'], 'hooked').touch()
        return super()._run_single_job(job_info)


class GapLaunchTests(unittest.TestCase):
    def test_straggler_reclaims_without_rewriting_logical_script(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            jobs = []
            native = root/'fixture.py'
            native.write_text("""import sys, time
from pathlib import Path
from ResourceLeaseClient import round_threads
logical = int(sys.argv[sys.argv.index('-t')+1])
assert logical == 4
if Path.cwd().name == 'slow':
    print(round_threads(logical), flush=True)
    Path('../started').touch()
    for _ in range(500):
        if round_threads(logical) == 8: break
        time.sleep(.01)
    print(round_threads(logical))
else:
    for _ in range(500):
        if Path('../started').exists(): break
        time.sleep(.01)
Path('process.log').write_text('GAP can be closed!')
Path('fixture.final.fa').write_text('>synthetic\\nACGT\\n')
""")
            script = f'python {native} --mode gapfiller -t 4\n'
            for i, name in enumerate(('fast','slow')):
                path = root/'03.gap_filling'/name; path.mkdir(parents=True)
                (path/'run.sh').write_text(script)
                jobs.append(dict(chromosome='chr', gap_id=i, direction='left', job_name=name, job_dir=str(path)))
            (path.parent/'job_manager_config.json').write_text(json.dumps(dict(jobs=jobs)))
            with patch('AutoGapfillerPart3.GapFillingAnalyzer'), patch.dict(os.environ,
                    PYTHONPATH=str(Path(tools.__file__).parent)+os.pathsep+os.environ.get('PYTHONPATH','')):
                result = HookedExecutor(root,workers=2,total_cpu=8).execute_jobs()
            self.assertEqual(result['completed'],2)
            self.assertTrue((path/'hooked').exists())
            self.assertEqual((path/'run.stdout.log').read_text().splitlines(), ['4','8'])
            self.assertEqual((path/'run.sh').read_text(),script)


class ScanTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.runtime = self.root/'runtime'; self.runtime.mkdir()
        self.parts = [self.root/'z.fa.gz', self.root/'a.fa', self.root/'empty.fa']
        self.parts[0].write_bytes(gzip.compress(b'>dup\nACACAC'+b'G'*400+b'\n>tie\nACACAC'+b'G'*400+b'\n>other\nGTGTGT\n'))
        self.parts[1].write_bytes(b'>dup second\nATATATAT\n>interior\nGTGTATAT\n>lower\nacac\n')
        self.parts[2].touch()

    def pipeline(self, run, i):
        out = self.root/f'{run}-{i}'; out.mkdir()
        patterns = out/'words'; patterns.write_text(['ACAC\nGTGT\n','ATAT\n'][i])
        obj = reads.FindExtensionReads.__new__(reads.FindExtensionReads)
        obj.strict_tools = True
        obj.roundInput = NS(elongation=NS(base=NS(thread=1),roundDir=str(out)))
        snapshot = {}
        count = obj._count_kmers_in_parts_using_rg
        def observe(words, parts):
            snapshot['rough'] = [(Path(p).name,Path(p).read_bytes()) for p in parts]
            snapshot['top'] = [(p.name,p.read_bytes()) for p in (out/'temp_hifi_stage1').glob('*.top1.fa')]
            snapshot['counts'] = count(words,parts)
            return snapshot['counts']
        obj._count_kmers_in_parts_using_rg = observe
        result = obj._run_kmer_filter_for_platform('', 'left', self.parts, 'hifi', str(out), patterns,
                                                    ['ACAC','ATAT','GGGG','GCGC'], 1)
        return snapshot, Path(result[0]).read_bytes() if result[0] else None, result[1:]

    def paired(self):
        streams = {}
        def capture(stage, script, manifest, threads, **kwargs):
            tools.run_parallel(stage, script, manifest, threads, **kwargs)
            parent = Path(manifest).parent
            if stage == 'rg-count':
                dest, run, glob = parent, parent.parent.name, '*.counts'
            elif stage == 'rg-fine':
                dest, run, glob = parent/'temp_hifi_stage2', parent.name, '*.final.fa'
            else:
                return
            streams[run,stage] = [(p.name, p.read_bytes()) for p in dest.glob(glob)]
        with patch.object(reads,'run_parallel',side_effect=capture):
            with patch.dict(os.environ, DEGAP_DISABLE_BATCH_SCAN='1'):
                expected = [self.pipeline('orig',i) for i in range(2)]
            with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(self.runtime)), ThreadPoolExecutor(2) as pool, \
                    patch.object(tools,'_rough_wave', wraps=tools._rough_wave) as wave:
                actual = list(pool.map(lambda i:self.pipeline('batch',i), range(2)))
                self.assertEqual(wave.call_count,1)
        for i in range(2):
            for stage in ('rg-count','rg-fine'):
                self.assertEqual(streams.get((f'orig-{i}',stage)), streams.get((f'batch-{i}',stage)))
        self.assertEqual(actual, expected)
        return actual

    def test_literal_router_suffixes_overlaps_and_case(self):
        words = [[b'ACAC',b'gta'],[b'CAC',b'ATAT'],[b'AC',b'ATAT'],[b'CACAC']]
        router = tools._RoughRouter(words)
        rng = random.Random(7)
        for seq in [b'ACACAC',b'ATAT',b'NNgta', b'acac',b'AC-CACAC'] + [
                bytes(rng.choices(b'ACGTNga-X',k=150)) for _ in range(400)]:
            expected = sum(1 << i for i,pats in enumerate(words) if any(p in seq for p in pats))
            self.assertEqual(router.owners(seq),expected)

    def test_private_rough_count_top1_and_final_streams(self):
        actual = self.paired()
        longest = dict(actual[0][0]['top'])['z.fa.gz.top1.fa']
        self.assertIn(b'>dup\n',longest)
        self.assertNotIn(b'>tie\n',longest)
        self.assertNotEqual(actual[0][0]['counts'],actual[1][0]['counts'])
        self.assertEqual(actual[0][0]['counts']['GGGG'],200)
        self.assertIn(b'>interior\n',actual[1][1])

    def test_frequency_100_vs_101_private_not_union(self):
        self.parts[0].write_bytes(gzip.compress(b'>onlyA\nACAC'+b'G'*400+b'\n>onlyB\nATAT'+b'G'*404+b'\n'))
        actual = self.paired()
        self.assertEqual([a[0]['counts']['GGGG'] for a in actual],[100,101])
        self.assertEqual([a[2][-1] for a in actual],[0,1])

    def test_multiline_falls_back(self):
        self.parts[1].write_bytes(b'>multiline\nATAT\nACAC\n')
        self.paired()
        self.assertEqual([p.read_text() for p in self.runtime.rglob('result')], ['false'])

    def test_header_match_replays_original_line_context(self):
        self.parts[1].write_bytes(b'>previous\nCCCC\n>header-ACAC\nGTGT\n')
        self.paired()
        self.assertEqual([p.read_text() for p in self.runtime.rglob('result')], ['false'])

    def test_disabled_filter_maps_the_full_platform_input(self):
        obj = reads.FindExtensionReads.__new__(reads.FindExtensionReads)
        obj.strict_tools = True
        obj.roundInput = NS(elongation=NS(roundDir=str(self.root),base=NS(data_type='ont',tag='left',thread=2,kmer_filter=False)))
        with patch.object(obj, 'kmerfilter', side_effect=AssertionError('unexpected scan')), \
                patch.object(obj,'_get_reads_path',return_value=str(self.parts[0])), \
                patch.object(obj,'_single_process_minimap2',return_value='ok') as mapper:
            self.assertEqual(obj.minimap2(),'ok')
            self.assertEqual(mapper.call_args.args[0],str(self.parts[0]))

    def test_cross_process_wave_opens_each_source_once(self):
        reqs = []
        for i, word in enumerate(('ACAC','ATAT')):
            private = self.root/str(i); private.mkdir()
            patterns = private/'words'; patterns.write_text(word+'\n')
            reqs.append(('hifi',self.parts,patterns,private))
        original_open = open
        def observed_open(path,*args,**kwargs):
            if not isinstance(path, int) and Path(path) in self.parts:
                with original_open(self.root/'opens','a') as log: log.write(str(path)+'\n')
            return original_open(path,*args,**kwargs)
        # gzip.open uses builtins.open, as does the plain source reader.
        with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(self.runtime)), patch('builtins.open', observed_open), \
                multiprocessing.get_context('fork').Pool(2) as pool:
            self.assertEqual(pool.starmap(tools.batched_rough_inputs,reqs),[True,True])
        self.assertEqual((self.root/'opens').read_text().splitlines(),list(map(str,self.parts)))
        self.assertNotEqual((self.root/'0/z.fa.gz.raw').read_bytes(),(self.root/'1/z.fa.gz.raw').read_bytes())

    def test_singleton_manifest_order_and_platform_do_not_mix(self):
        patterns = self.root/'p'; patterns.write_text('ACAC\n')
        def scan(args):
            p, parts = args
            return tools.batched_rough_inputs(p, parts, patterns, self.root, window=.06)
        with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(self.runtime)), ThreadPoolExecutor(3) as pool:
            self.assertEqual(list(pool.map(scan,[('hifi',self.parts),('ont',self.parts),('hifi',self.parts[::-1])])),[False]*3)
        self.assertEqual(len(list(self.runtime.glob('*'))),3)

    def test_corrupt_gzip_fails_all_waiters_and_reference(self):
        self.parts[0].write_bytes(self.parts[0].read_bytes()[:-5])
        with self.assertRaises(subprocess.CalledProcessError):
            self.pipeline('orig',0)
        with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(self.runtime)), ThreadPoolExecutor(2) as pool:
            futures = [pool.submit(self.pipeline,'batch',i) for i in range(2)]
            for f in futures:
                with self.assertRaises((OSError,EOFError)):
                    f.result(timeout=10)
