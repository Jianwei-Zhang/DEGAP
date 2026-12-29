"""Tiny command/stream parity fixtures. Never run a native assembler."""
import gzip
import json
import os
import random
import time
import signal
import shutil
import importlib.util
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


def until(predicate, timeout=5):
    end = time.monotonic()+timeout
    while not predicate():
        if time.monotonic() >= end:
            raise AssertionError('fixture watchdog expired')
        time.sleep(.015)


class Broker(socketserver.UnixStreamServer):
    """One burst slot, separate CPU-only slot; verify identity at the wire."""
    def __init__(self, path):
        server = self
        class Handler(socketserver.StreamRequestHandler):
            def handle(self):
                msg = json.loads(self.rfile.readline())
                if server.drop_op == msg.get('op'):
                    return  # simulate genuine transport drop (EOF without reply)
                reply = server.dispatch(msg)
                self.wfile.write(json.dumps(reply).encode()+b'\n')
        super().__init__(str(path), Handler)
        self.events = []
        self.live = {}
        self.deny = None
        self.drop_op = None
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
        if op == 'cancel':
            rows = [row for row in self.live.values() if row['scope'] == msg['scope']]
            for row in rows:
                row['cancelled'] = True
            return dict(status='ok', cancelled=len(rows))
        if op == 'status':
            row = self.live.get(msg.get('lease_id'))
            return dict(status='ok', active_leases=len(self.live), cancelled=not row or row.get('cancelled', False))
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


def start_broker(test):
    path = test.root/'broker'
    server = Broker(path)
    thread = threading.Thread(target=server.serve_forever, kwargs=dict(poll_interval=.01)); thread.start()
    test.addCleanup(server.server_close); test.addCleanup(thread.join); test.addCleanup(server.shutdown)
    env = patch.dict(os.environ, CGAT_RESOURCE_BROKER=str(path), CGAT_RESOURCE_TOKEN='test-only', CGAT_RESOURCE_SCOPE='test:run')
    env.start(); test.addCleanup(env.stop)
    return server


class GrantTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(); self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.server = start_broker(self)
        self.client = BrokerClient.from_env()

    def test_admission_failure_never_executes(self):
        self.assertIsNone(BrokerClient.from_env({}))
        self.assertIsNone(BrokerClient.from_env({'CGAT_RESOURCE_BROKER': ''}))
        with self.assertRaises(BrokerUnavailableError):
            BrokerClient.from_env({'CGAT_RESOURCE_BROKER': 'relative/broker.sock'})
        with self.assertRaises(BrokerUnavailableError):
            BrokerClient.from_env({'CGAT_RESOURCE_BROKER': '/abs/broker.sock'})
        for deny in ['request', 'started']:
            self.server.deny = deny
            with self.assertRaises(BrokerUnavailableError):
                self.client.run_supervised(['touch', self.root/'ran'], req_dict=request('hifiasm','attempt',2,6<<30))
        self.assertFalse((self.root/'ran').exists())
        os.unlink(self.client.path)
        with self.assertRaises(BrokerUnavailableError):
            self.client.acquire(request('hifiasm','retry',2,6<<30))

    def test_post_exit_finished_ack_hiccup_does_not_fail_completed_rc0_command(self):
        # Finding #4: explicit negative protocol refusal on finished MUST fail closed.
        self.server.deny = 'finished'
        with self.assertRaises(BrokerUnavailableError):
            self.client.run_supervised(['true'], req_dict=request('fixture', 'rc0-explicit-deny', 1))
        self.server.deny = None
        # Genuine post-exit transport drop after proven non-cancelled completion returns rc=0 cleanly.
        self.server.drop_op = 'finished'
        try:
            code, grant = self.client.run_supervised(['true'], req_dict=request('fixture', 'rc0-ack-drop', 1))
            self.assertEqual(code, 0)
            self.assertEqual(grant['cpu'], 1)
        finally:
            self.server.drop_op = None

    def test_live_cancel_and_broker_loss_before_poll_fail_closed(self):
        """Finding #4: Live cancel or socket unlink before next poll MUST NOT return rc=0."""
        # Case 1: live cancel while child waits, then release immediately (well before 1s poll)
        ready1, release1 = self.root / 'ready1', self.root / 'rel1'
        with ThreadPoolExecutor(1) as pool:
            f = pool.submit(
                self.client.run_supervised,
                ['sh', '-c', f'touch {ready1}; while [ ! -f {release1} ]; do sleep .01; done'],
                req_dict=request('fixture', 'live-cancel-fast', 1),
            )
            until(ready1.exists)
            self.assertEqual(self.client.cancel()['cancelled'], 1)
            release1.touch()
            with self.assertRaises(BrokerUnavailableError):
                f.result(timeout=8)
        self.assertFalse(self.server.live)
        self.assertEqual(self.server.events[-1][1]['exit_status'], 'error')

        # Case 2: socket unlinked while child waits, then release immediately
        ready2, release2 = self.root / 'ready2', self.root / 'rel2'
        with ThreadPoolExecutor(1) as pool:
            f = pool.submit(
                self.client.run_supervised,
                ['sh', '-c', f'touch {ready2}; while [ ! -f {release2} ]; do sleep .01; done'],
                req_dict=request('fixture', 'broker-loss-fast', 1),
            )
            until(ready2.exists)
            os.unlink(self.client.path)
            release2.touch()
            with self.assertRaises(BrokerUnavailableError):
                f.result(timeout=8)

    def test_strict_guarded_prepare_protocol_and_managed_rough_wave_clean_shutdown(self):
        """Finding #3: Strict prepare/ready_group/guarded=True protocol completes with 0 leaked leases."""
        class StrictGuardedBroker(socketserver.UnixStreamServer):
            def __init__(self, path):
                srv = self
                class H(socketserver.StreamRequestHandler):
                    def handle(self):
                        msg = json.loads(self.rfile.readline())
                        self.wfile.write(json.dumps(srv.dispatch(msg)).encode() + b'\n')
                super().__init__(str(path), H)
                self.prep = None
                self.live = {}
                self.count = 0
                self.ops = []
            def dispatch(self, msg):
                op = msg['op']
                assert msg.pop('token') == 'strict-tok'
                self.ops.append(op)
                if op == 'prepare':
                    if self.prep is not None:
                        return dict(status='queued', retry_after=.02)
                    self.prep = f'prep-{self.count}'
                    return dict(status='ready', prep_id=self.prep)
                if op == 'release_prepare':
                    if msg.get('prep_id') == self.prep:
                        self.prep = None
                    return dict(status='ok')
                if op == 'request':
                    guarded = 'ready_group' in msg
                    if guarded:
                        assert msg.get('prep_id') == self.prep
                        rg = msg['ready_group']
                        assert os.getpgid(rg['pid']) == rg['pgid'] == rg['pid']
                        self.prep = None
                    self.count += 1
                    lid = f'L{self.count}'
                    self.live[lid] = dict(guarded=guarded, pid=msg['ready_group']['pid'] if guarded else None)
                    return dict(status='grant', lease_id=lid, cpu=msg['min_cpu'], peak_bytes=msg['peak_bytes'])
                if op == 'started':
                    row = self.live[msg['lease_id']]
                    if msg.get('guarded', False) != row['guarded']:
                        return dict(status='denied', reason='supervision_mode_changed')
                    if row['pid'] is None:
                        row['pid'] = msg['pid']
                    return dict(status='ok')
                if op == 'status':
                    row = self.live.get(msg.get('lease_id'))
                    return dict(status='ok', active_leases=len(self.live), cancelled=False if (not msg.get('lease_id') or row) else True, draining=False)
                if op == 'finished':
                    row = self.live.get(msg['lease_id'])
                    if not row or not row['pid']:
                        return dict(status='denied', reason='exit_unverified')
                    try:
                        os.killpg(row['pid'], 0)
                    except ProcessLookupError:
                        pass
                    else:
                        return dict(status='denied', reason='exit_unverified')
                    del self.live[msg['lease_id']]
                    return dict(status='ok')
                return dict(status='denied', reason='unknown_op')

        sock = self.root / 'strict.sock'
        srv = StrictGuardedBroker(sock)
        t = threading.Thread(target=srv.serve_forever, kwargs=dict(poll_interval=.01)); t.start()
        self.addCleanup(srv.server_close); self.addCleanup(t.join); self.addCleanup(srv.shutdown)
        strict_env = dict(CGAT_RESOURCE_BROKER=str(sock), CGAT_RESOURCE_TOKEN='strict-tok', CGAT_RESOURCE_SCOPE='strict:run')
        with patch.dict(os.environ, strict_env):
            c = BrokerClient.from_env()
            code, _ = c.run_supervised(['true'], req_dict=request('fixture', 'strict-true', 1))
            self.assertEqual(code, 0)
            self.assertIn('prepare', srv.ops)
            self.assertEqual(srv.live, {})
            self.assertIsNone(srv.prep)
            # Two-member broker-managed rough wave must leave 0 active leases and allow follow-up requests
            rt = self.root / 'strict-rt'; rt.mkdir()
            part = self.root / 'one.fa'; part.write_text('>r1\nACACACAC\n')
            reqs = []
            for i in range(2):
                d = self.root / f'm{i}'; d.mkdir()
                pat = d / 'p'; pat.write_text('ACAC\n')
                reqs.append(('hifi', [part], pat, d))
            with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(rt)), ThreadPoolExecutor(2) as pool:
                res = list(pool.map(lambda a: tools.batched_rough_inputs(*a, window=.2), reqs))
            self.assertEqual(res, [True, True])
            self.assertEqual(srv.live, {})
            self.assertIsNone(srv.prep)
            # Follow-up request must still run cleanly
            code2, _ = c.run_supervised(['true'], req_dict=request('fixture', 'after-wave', 1))
            self.assertEqual(code2, 0)
            self.assertEqual(srv.live, {})

    def test_missing_proc_thread_self_children_still_waits_for_adopted_writer(self):
        """Finding #5: Unreadable /proc/thread-self/children falls back to /proc PPID scan."""
        from ResourceLeaseClient import _children
        orig_read_text = Path.read_text
        def hide_children(self_p, *a, **kw):
            s = str(self_p)
            if s == '/proc/thread-self/children' or s.endswith('/children'):
                raise FileNotFoundError(s)
            return orig_read_text(self_p, *a, **kw)
        child = subprocess.Popen(['sleep', '10'])
        try:
            with patch.object(Path, 'read_text', hide_children):
                found = _children()
            self.assertIn(child.pid, found)
        finally:
            child.kill(); child.wait()

        # End-to-end guardian test with hidden /proc/*/children via sitecustomize
        hook_dir = self.root / 'hook_pkg'; hook_dir.mkdir()
        (hook_dir / 'sitecustomize.py').write_text(
            "from pathlib import Path\n"
            "_orig = Path.read_text\n"
            "def _patched(self, *a, **kw):\n"
            "    s = str(self)\n"
            "    if s == '/proc/thread-self/children' or s.endswith('/children'):\n"
            "        raise FileNotFoundError(s)\n"
            "    return _orig(self, *a, **kw)\n"
            "Path.read_text = _patched\n"
        )
        marker = self.root / 'adopted_done'
        env = dict(os.environ, PYTHONPATH=str(hook_dir) + os.pathsep + os.environ.get('PYTHONPATH', ''))
        code, _ = self.client.run_supervised(
            ['bash', '-c', f'(setsid sh -c "sleep .25; touch {marker}") </dev/null >/dev/null 2>&1 &'],
            req_dict=request('scan', 'adopted-fallback', 1),
            env=env,
        )
        self.assertEqual(code, 0)
        self.assertTrue(marker.is_file())

    def test_hifiasm_debug_snapshot_env_populates_pre_snapshot(self):
        """Smaller defect: DEGAP_DEBUG_SYSTEM_SNAPSHOT=1 must not fail with UnboundLocalError on subprocess."""
        fa = self.root / 'snap.fa'; fa.write_text('>r1\nACGT\n>r2\nTGCA\n')
        obj = FindExtensionContigs.__new__(FindExtensionContigs)
        obj.data_type, obj.strict_tools = 'hifi', False
        obj.extensionReads = NS(roundInput=NS(elongation=NS(roundDir=str(self.root / 'snap_run'), base=NS(thread=1))))
        obj.prepareHifiasmReads = lambda: str(fa)
        def fake_run(cmd, **kw):
            if isinstance(cmd, str) and cmd.startswith('hifiasm '):
                gfa = self.root / 'snap_run/hifiasm/PotentialExtensionContig.asm.p_ctg.gfa'
                gfa.write_text('S\tc1\tACGT\n')
            return subprocess.CompletedProcess(cmd, 0, 'ok-snap\n', '')
        with patch.dict(os.environ, {'DEGAP_DEBUG_SYSTEM_SNAPSHOT': '1', 'CGAT_RESOURCE_BROKER': ''}), \
             patch('FindExtensionContigs.shutil.which', return_value='/fixture/hifiasm'), \
             patch('FindExtensionContigs.subprocess.run', side_effect=fake_run):
            obj.hifiasm()
        pre = self.root / 'snap_run/hifiasm/hifiasm.pre.snapshot.txt'
        post = self.root / 'snap_run/hifiasm/hifiasm.post.snapshot.txt'
        self.assertTrue(pre.is_file() and post.is_file())
        self.assertGreater(pre.stat().st_size, 0)
        self.assertIn('ok-snap', pre.read_text())
        self.assertIn('ok-snap', post.read_text())

    def test_hifiasm_peak_bytes_gz_uses_stat_estimate_without_decompression(self):
        fake_gz = self.root / 'reads.fa.gz'
        # Intentionally non-gzip bytes: proves hifiasm_peak_bytes never calls gzip.open!
        fake_gz.write_bytes(b'X' * 1024)
        plain = self.root / 'plain.fa'
        plain.write_bytes(b'Y' * 2048)
        expected_size = 1024 * 4 + 2048
        expected = max((16 << 30) + 12 * expected_size, (6 << 30) + 32 * expected_size)
        self.assertEqual(hifiasm_peak_bytes([fake_gz, plain]), expected)

    def test_setup_rejections_before_admission(self):
        req = request('fixture','preflight',1)
        for kwargs,error in [({'cwd':self.root/'absent'}, FileNotFoundError),
                             ({'stdout':subprocess.PIPE}, ValueError), ({'stderr':subprocess.PIPE}, ValueError)]:
            with self.assertRaises(error):
                self.client.run_supervised([sys.executable,'-c','print("x"*100000)'], req_dict=req, **kwargs)
        with patch('ResourceLeaseClient.subprocess.Popen', side_effect=OSError('spawn failed')):
            with self.assertRaisesRegex(OSError,'spawn failed'):
                self.client.run_supervised(['true'], req_dict=req)
        self.assertEqual(self.server.events,[])

    def test_authoritative_sigchld_ignored_exit(self):
        previous = signal.signal(signal.SIGCHLD, signal.SIG_IGN)
        try:
            code,_ = self.client.run_supervised(['sh','-c','exit 7'],req_dict=request('fixture','exit',1))
            self.assertEqual(code,7)
        finally:
            signal.signal(signal.SIGCHLD, previous)
        self.assertFalse(self.server.live)

    def test_owner_death_after_started(self):
        marker = self.root/'native'
        cmd = ['sh','-c',f'sleep 30 & echo $! > {marker}; wait']
        env = dict(os.environ, PYTHONPATH=str(Path(tools.__file__).parent))
        proc = subprocess.Popen([sys.executable,'-c',f'from ResourceLeaseClient import *; BrokerClient.from_env().run_supervised({cmd!r},req_dict=request("x","y",1))'], env=env)
        try:
            until(lambda: marker.exists() and marker.stat().st_size)
            child = Path('/proc', marker.read_text().strip())
            proc.kill(); proc.wait()
            until(lambda: not self.server.live)
            self.assertFalse(child.exists())
        finally:
            proc.kill(); proc.wait()

    def test_stopped_guardian_timeout(self):
        for stop in ('registered','protocol'):
            marker = self.root/stop
            with ThreadPoolExecutor(1) as pool:
                f = pool.submit(self.client.run_supervised,['sh','-c',f'sleep 30 & echo $! > {marker}; wait'], req_dict=request('fixture',stop,1),timeout=.4)
                until(lambda: marker.exists() and marker.stat().st_size)
                pid = next(iter(self.server.live.values()))['pid']
                if stop == 'protocol':
                    pid = int(Path(f'/proc/{pid}/stat').read_text().rsplit(')',1)[1].split()[1])
                os.kill(pid,signal.SIGSTOP)
                with self.assertRaises(subprocess.TimeoutExpired):
                    f.result(timeout=8)
            self.assertFalse(Path('/proc',marker.read_text().strip()).exists())
            self.assertFalse(self.server.live)

    def test_cancel_stopped_protocol_guardian_without_timeout(self):
        marker = self.root/'pids'
        with ThreadPoolExecutor(1) as pool:
            f = pool.submit(self.client.run_supervised,
                            ['sh', '-c', f'sleep 30 & echo "$$ $!" > {marker}; wait'],
                            req_dict=request('fixture', 'no-timeout', 1))
            until(lambda: marker.exists() and marker.stat().st_size)
            leader, child = map(int, marker.read_text().split())
            guardian = int(Path(f'/proc/{leader}/stat').read_text().rsplit(')', 1)[1].split()[1])
            stat = Path(f'/proc/{guardian}/stat')
            os.kill(guardian, signal.SIGSTOP)
            try:
                until(lambda: stat.read_text().rsplit(')', 1)[1].split()[0] == 'T')
                self.assertEqual(self.client.cancel()['cancelled'], 1)
                with self.assertRaisesRegex(BrokerUnavailableError, 'cancelled'):
                    f.result(timeout=8)
                self.assertFalse(any(Path(f'/proc/{pid}').exists() for pid in (leader, child)))
                self.assertEqual(self.client.status()['active_leases'], 0)
            finally:
                if not f.done():  # failed watchdog only; never help the success case
                    os.kill(guardian, signal.SIGCONT)

    def test_invalid_threads_do_not_launch(self):
        from ResourceLeaseClient import set_round_provider
        for count in (0,-1,True,1.5,'2'):
            with self.assertRaises(ValueError):
                tools.run_parallel('fixture','script','manifest',count)
        with patch.dict(os.environ, CGAT_RESOURCE_BROKER=str(self.root/'absent')):
            with self.assertRaises(ValueError):
                tools.shell_command('minimap2 -t -1 ref query',True)
        previous = set_round_provider(lambda _:0)
        try:
            with self.assertRaises(ValueError): round_threads(1)
        finally: set_round_provider(previous)
        for value in ('0 4 1','4 0 1','4 4 -1'):
            budget = self.root/'budget'; budget.write_text(value)
            with patch.dict(os.environ,DEGAP_GAP_BUDGET=str(budget)), self.assertRaises(ValueError): round_threads(4)
        self.assertFalse(self.server.events)

    def test_fixed_argv_requires_full_grant(self):
        grant = self.server.dispatch
        def deny_over_cpu(msg):
            if msg['op']=='request' and msg['min_cpu']>1:
                return {'status':'unsupported','reason':'exceeds_job_cap'}
            return grant(msg)
        marker = self.root/'fixed'
        with patch.object(self.server,'dispatch',side_effect=deny_over_cpu), self.assertRaises(BrokerUnavailableError):
            self.client.run_supervised(['touch',marker],req_dict=request('fixture','fixed',8))
        self.assertFalse(marker.exists())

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

    def test_wide_gap_workers_queue_on_assembler_peak_not_worker_count(self):
        # Use real request construction and socket admission, but no native
        # process. The fixture broker's 24 GiB fits only one >=16 GiB peak.
        self.server.socket.listen(32)
        configs = self.root / '03.gap_filling'
        configs.mkdir()
        (configs / 'job_manager_config.json').write_text('{"jobs":[]}')
        fa = self.root / 'reads.fa'
        fa.write_text('>a\nACGT\n>b\nTGCA\n')

        def supervise(command, *, req_dict, **kwargs):
            self.assertEqual(req_dict['stage'], 'hifiasm')
            self.assertEqual(req_dict['peak_bytes'], hifiasm_peak_bytes([fa]))
            grant = self.client.acquire(req_dict, timeout_seconds=10)
            try:
                self.assertTrue(self.server.queued_event.wait(5))
                self.assertEqual(list(self.server.live), [grant['lease_id']])
                argv = command(grant['cpu'])
                Path(argv[argv.index('-o') + 1] + '.p_ctg.gfa').write_text('S\tfixture\tACGT\n')
                return 0, dict(grant, argv=argv)
            finally:
                self.client.finished(grant['lease_id'])

        def assemble(idx):
            obj = FindExtensionContigs.__new__(FindExtensionContigs)
            obj.data_type, obj.strict_tools = 'hifi', True
            elongation = NS(roundDir=str(self.root / f'{workers}-{idx}'), base=NS(thread=2))
            obj.extensionReads = NS(roundInput=NS(elongation=elongation))
            obj.prepareHifiasmReads = lambda: str(fa)
            obj.hifiasm()

        for workers in (8, 12):
            executor = JobExecutor(self.root, workers=workers, total_cpu=workers * 2)
            executor.runtime_dir = str(self.root)
            executor._publish_remaining(workers)
            self.server.queued_event.clear()
            self.server.events.clear()
            with self.subTest(workers=workers), patch.dict(os.environ, executor._worker_env()), \
                 patch('FindExtensionContigs.shutil.which', return_value='/fixture/hifiasm'), \
                 patch('FindExtensionContigs.subprocess.run', side_effect=AssertionError('native launch')), \
                 patch.object(BrokerClient, 'run_supervised', side_effect=supervise), \
                 ThreadPoolExecutor(executor.workers) as pool:
                list(pool.map(assemble, range(workers)))
                self.assertEqual([op for op, _ in self.server.events], ['request', 'finished'] * workers)
                self.assertFalse(self.server.live)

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
        fa = self.root/'input.fa'; fa.write_text('>r1\nATGC\n>r2\nCGTA\n')
        ont = self.root/'ont.fa'; ont.write_text('>q1\nACGTACGT\n>q2\nTGCATGCA\n')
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
            launch = json.loads((self.root/'mixed/hifiasm/launch.json').read_text())['launch']
            self.assertEqual(launch['policy'],'elastic')
            self.assertEqual(launch['grant']['cpu'],1)
            self.assertEqual(launch['executed_argv'][0],str(native))
            self.assertFalse((self.root/'mixed/hifiasm/hifiasm.pre.snapshot.txt').exists())
            self.assertFalse((self.root/'mixed/hifiasm/hifiasm.post.snapshot.txt').exists())
            with self.assertRaisesRegex(ValueError, 'Incompatible cached assembler'):
                assemble('mixed')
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
        self.server.deny = 'request'
        _admit_alignment(*args)  # valid cache even with broker denying every request
        (directory/'alignment.coords').write_text('changed')
        with self.assertRaises(ValueError):
            _admit_alignment(*args)
        self.assertEqual(first,{p.name:p.read_bytes() for p in directory.glob('*.json')})
        grants = [r for op,r in self.server.events if op=='request']
        self.assertEqual([(r['stage'],r['desired_cpu']) for r in grants],[('tel-alignment',1)])

    def test_family_stage_identity_fences_policy_not_headroom(self):
        from FamilyRound import SingleRound
        from ExtensionFamilies import fingerprint
        def run(factory):
            runner = SingleRound(NS(), context={'logical_threads':4})
            self.assertEqual(len(runner.context['launch_helper']),64)
            return runner._stage(self.root,'assembly',fingerprint(runner.context),factory)
        with patch.dict(os.environ,DEGAP_ELASTIC_HIFIASM='1'):
            self.assertEqual(run(lambda _: {'fixture':'elastic'}), {'fixture':'elastic'})
            with patch.dict(os.environ,DEGAP_GAP_BUDGET='new-headroom-not-a-scientific-input'):
                self.assertEqual(run(lambda _: self.fail('unexpected recomputation')), {'fixture':'elastic'})
        with patch.dict(os.environ,DEGAP_ELASTIC_HIFIASM='0'), self.assertRaisesRegex(ValueError,'Stage inputs changed'):
            run(lambda _: self.fail('incompatible assembly accepted'))

    def test_gap_and_endpoint_launch_boundaries(self):
        executor = JobExecutor.__new__(JobExecutor)
        executor.main_output_dir = self.root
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


class CtgResumeTests(unittest.TestCase):
    def test_filtering_enabled_resume_and_changed_shard(self):
        from FamilyCtgLinker import CtgFamilyPipeline
        from tests.test_family_ctglinker import ExactOverlap
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = ''.join(random.Random(9913).choices('ACGT', k=100))
            genome, reads_file, out = root/'genome.fa', root/'reads.fa', root/'out'
            genome.write_text(f'>one\n{truth[:30]}\n>two\n{truth[18:48]}\n')
            reads_file.write_text(f'>read\n{truth}\n')
            shard = out/'hifi_reads_part'/'shard.fa'
            shard.parent.mkdir(parents=True)
            shutil.copyfile(reads_file, shard)
            base = NS(out=str(out), genomeSeq=str(genome), data_type='hifi', reads=str(reads_file),
                      readsDict={}, ont_reads=None, ont_readsDict=None, thread=1, seedLen=1,
                      hifiSeedLen=1, ontSeedLen=None, edge=5, kmer_filter=True, kmer_size=5,
                      kmer_num=4, MaximumExtensionRound=0, MaximunExtensionLength=None)
            def pipeline():
                return CtgFamilyPipeline(base, overlap=ExactOverlap(), extend=lambda *_: self.fail('assembly'))
            first = pipeline().run()
            resumed = pipeline()
            self.assertEqual(resumed.run(), first)
            self.assertFalse(resumed.overlap.calls, 'resume repeated a completed search')
            shard.write_text(shard.read_text().replace(truth, truth[::-1]))
            with self.assertRaisesRegex(ValueError, 'input, parameters or code changed'):
                pipeline().run()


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

    def test_pinned_plain_baseline_and_versioned_gzip(self):
        # Run the actual release reader and complete plain-format filter, not a
        # second copy of the new reference. One shard has no ordering ambiguity.
        repo = Path(tools.__file__).resolve().parents[1]
        def load(name, module):
            path = self.root/(module+'.py')
            path.write_bytes(subprocess.check_output(['git','show',f'6443902b:bin/{name}.py'],cwd=repo))
            spec = importlib.util.spec_from_file_location(module,path)
            obj = importlib.util.module_from_spec(spec); spec.loader.exec_module(obj)
            return obj
        old_tools = load('FamilyTools','pinned_tools')
        with patch.dict(sys.modules,FamilyTools=old_tools):
            old = load('FindExtensionReads','pinned_reads')
        plain = self.root/'plain.fa'; plain.write_bytes(b'>dup\nACACGTGT\n>other\nATATGTGT\n')
        self.parts = [plain]
        with patch.object(reads, 'FindExtensionReads', old.FindExtensionReads):
            before = self.pipeline('pin',0)
        current = self.pipeline('plain',0)
        self.assertEqual(before,current)
        gz = self.root/'plain.fa.gz'; gz.write_bytes(gzip.compress(plain.read_bytes())); self.parts=[gz]
        with patch.object(reads, 'FindExtensionReads', old.FindExtensionReads):
            compressed_pin = self.pipeline('gzip-pin',0)
        gzip_aware = self.pipeline('gzip-aware',0)
        self.assertNotEqual(compressed_pin[1],current[1])
        self.assertEqual(gzip_aware[1:],current[1:])

    def test_manifest_order_with_reclaimed_real_parallel(self):
        with tempfile.TemporaryDirectory(dir='/dev/shm') as tmp:
            d = Path(tmp); runtime=d/'runtime'; runtime.mkdir()
            parts=[]
            for name,seq in [('a','ACGTA'),('b','ACGTC')]:
                path=d/(name+'.fa');path.write_text(f'>dup\n{seq}\n');parts.append(path)
            hook = d/'delay'; hook.write_text('if [[ "$0" == */hifi_stage1.sh && "${@: -1}" == */a.fa ]]; then sleep .35; fi\n')
            budget = d/'budget';budget.write_text('2 2 1')
            def run(name):
                out=d/name;out.mkdir();pat=out/'p';pat.write_text('ACGT\n')
                obj=reads.FindExtensionReads.__new__(reads.FindExtensionReads);obj.strict_tools=True
                obj.roundInput=NS(elongation=NS(base=NS(thread=1),roundDir=str(out)))
                result=obj._run_kmer_filter_for_platform('','left',parts,'hifi',str(out),pat,['GGGG'],1)
                return Path(result[0]).read_bytes()
            with patch.dict(os.environ,BASH_ENV=str(hook)):
                one=run('one')
                with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(runtime), DEGAP_GAP_BUDGET=str(budget)), ThreadPoolExecutor(2) as pool:
                    two=list(pool.map(run,['two','three']))
            self.assertEqual([one,*two],[b'>dup\nACGTA\n']*3)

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
        self.assertFalse(list(self.runtime.rglob('wave-*')))  # consumed waves are reclaimed

    def test_header_match_replays_original_line_context(self):
        self.parts[1].write_bytes(b'>previous\nCCCC\n>header-ACAC\nGTGT\n')
        self.paired()
        self.assertFalse(list(self.runtime.rglob('wave-*')))  # consumed waves are reclaimed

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

    def test_healthy_delayed_wave_replays_exact_reader(self):
        expected = self.pipeline('reference', 1)
        routing, detached = threading.Event(), threading.Event()
        follower = threading.current_thread()
        clock = NS(sleep=time.sleep, monotonic=lambda: time.monotonic() +
                   (1801 if routing.is_set() and threading.current_thread() is follower else 0))
        route = tools._rough_wave
        def delayed(*args):
            routing.set()
            self.assertTrue(detached.wait(8), 'healthy follower did not detach')
            return route(*args)
        def observe(*args):
            result = tools.batched_rough_inputs(*args)
            self.assertIsInstance(result, tools.DetachedRoughReplay)
            self.assertFalse(list(Path(args[3]).iterdir()), 'partial spools published')
            detached.set()
            return result
        word = self.root/'pattern'; word.write_text('ACAC\n')
        with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(self.runtime)), \
                patch.object(tools, 'time', clock), patch.object(tools, '_rough_wave', delayed), \
                patch.object(reads, 'batched_rough_inputs', observe), ThreadPoolExecutor(1) as pool:
            leader = pool.submit(tools.batched_rough_inputs, 'hifi', self.parts, word, self.root, window=.6)
            until(lambda: list(self.runtime.rglob('*.req')))
            self.assertEqual(self.pipeline('follower', 1), expected)
            self.assertTrue(leader.result(timeout=5))
        self.assertFalse(list(self.runtime.rglob('wave-*')))

    def test_detached_replay_held_slot_binds_original_inputs(self):
        expected = self.pipeline('reference', 1)
        self.assertEqual(expected[1], b'>dup second\nATATATAT\n>interior\nGTGTATAT\n')
        server = start_broker(self)
        client = BrokerClient.from_env()
        word = self.root/'leader.words'; word.write_text('ACAC\n')
        marker = self.root/'native-started'
        hook = self.root/'bash-env'
        hook.write_text(f'if [[ "$0" == */hifi_stage1.sh ]]; then touch "{marker}"; fi\n')
        for changed in (False, True):
            with self.subTest(changed=changed):
                route_queued, rough_queued = threading.Event(), threading.Event()
                leader_out = self.root/f'leader-{changed}'; leader_out.mkdir()
                release = self.root/f'release-{changed}'
                follower = threading.local()
                clock = NS(sleep=time.sleep, monotonic=lambda: time.monotonic() +
                           (1801 if getattr(follower, 'active', False) and route_queued.is_set() else 0))
                def dispatch(msg):
                    reply = Broker.dispatch(server, msg)
                    if reply['status'] == 'queued':
                        {'rg-route': route_queued, 'rg-rough': rough_queued}[msg['stage']].set()
                    return reply
                def replay():
                    follower.active = True
                    return self.pipeline(f'replay-{changed}', 1)
                marker.unlink(missing_ok=True)
                with patch.object(server, 'dispatch', dispatch), patch.object(tools, 'time', clock), \
                        patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(self.runtime), BASH_ENV=str(hook)), \
                        ThreadPoolExecutor(3) as pool:
                    holder = pool.submit(client.run_supervised,
                                         ['sh','-c',f'while [ ! -f {release} ]; do sleep .05; done'],
                                         req_dict=request('holder','fixture',1,24<<30), timeout=15)
                    try:
                        until(lambda: client.status()['active_leases'] == 1)
                        leader = pool.submit(tools.batched_rough_inputs, 'hifi', self.parts, word, leader_out)
                        until(lambda: list(self.runtime.rglob('*.req')))
                        reader = pool.submit(replay)
                        self.assertTrue(rough_queued.wait(6) and route_queued.is_set())
                        if changed:
                            shard = self.parts[1]; original = shard.read_bytes()
                            shard.write_bytes(original.replace(b'ATAT', b'CCCC'))
                        release.touch()
                        if changed:
                            with self.assertRaisesRegex(tools.RoughScanError, 'Detached rough scan input changed'):
                                reader.result(6)
                            with self.assertRaises(tools.RoughScanError):
                                leader.result(6)
                            self.assertFalse(list(leader_out.iterdir()))
                            out = self.root/'replay-True-1'
                            self.assertFalse(list((out/'temp_hifi_stage1').iterdir()))
                            self.assertFalse(list(out.glob('.rough-inputs-*')))
                            self.assertFalse(marker.exists(), 'rebound native scan was launched')
                        else:
                            self.assertEqual(reader.result(8), expected)
                            self.assertTrue(leader.result(6) and marker.exists())
                        self.assertEqual(holder.result(6)[0], 0)
                        self.assertEqual(client.status()['active_leases'], 0)
                    finally:
                        release.touch()

    def test_detached_empty_scan_revalidates_before_publication(self):
        # Native scan really emits empty files. Change only the request pattern
        # after native exit, before the caller can publish or decide no-hit.
        self.parts = [self.parts[2]]
        def detached(platform, parts, words, private):
            return tools.DetachedRoughReplay(tuple(tools._manifest(parts)), words, words.read_bytes())
        def finish(stage, script, manifest, threads, **kwargs):
            tools.run_parallel(stage, script, manifest, threads, **kwargs)
            outputs = list(Path(kwargs['script_args'][1]).glob('*.rough.fa'))
            self.assertEqual([p.read_bytes() for p in outputs], [b''])
            (Path(manifest).parent/'words').write_text('CCCC\n')
        with patch.object(reads, 'batched_rough_inputs', detached), patch.object(reads, 'run_parallel', finish):
            with self.assertRaisesRegex(tools.RoughScanError, 'Detached rough scan input changed'):
                self.pipeline('empty', 1)
        out = self.root/'empty-1'
        self.assertFalse(list((out/'temp_hifi_stage1').iterdir()))
        self.assertFalse(list(out.glob('.rough-inputs-*')))

    def test_corrupt_gzip_fails_all_waiters_and_reference(self):
        self.parts[0].write_bytes(self.parts[0].read_bytes()[:-5])
        with self.assertRaises(subprocess.CalledProcessError):
            self.pipeline('orig',0)
        with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(self.runtime)), ThreadPoolExecutor(2) as pool:
            futures = [pool.submit(self.pipeline,'batch',i) for i in range(2)]
            for f in futures:
                with self.assertRaises((OSError,EOFError)):
                    f.result(timeout=10)

    def test_wave_handoff_rejects_member_pattern_and_shard_mutation(self):
        """Finding #10: Per-member handoff rejects pattern or shard changes before accepting spools."""
        shard = self.root / 'handoff.fa'
        shard.write_text('>1\nAAAA\n>2\nCCCC\n')
        orig_wave = tools._rough_wave

        # Case 1: member 2 pattern changes from AAAA to CCCC before _rough_wave finishes
        d1, d2 = self.root / 'h1', self.root / 'h2'
        d1.mkdir(); d2.mkdir()
        p1, p2 = d1 / 'pat', d2 / 'pat'
        p1.write_text('AAAA\n'); p2.write_text('AAAA\n')
        def mutate_member2_pattern(*args):
            p2.write_text('CCCC\n')
            return orig_wave(*args)
        with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(self.runtime)), \
             patch.object(tools, '_rough_wave', side_effect=mutate_member2_pattern), \
             ThreadPoolExecutor(2) as pool:
            f1 = pool.submit(tools.batched_rough_inputs, 'hifi', [shard], p1, d1, window=.3)
            f2 = pool.submit(tools.batched_rough_inputs, 'hifi', [shard], p2, d2, window=.3)
            self.assertTrue(f1.result(timeout=8))
            with self.assertRaisesRegex(tools.RoughScanError, 'Rough scan request changed'):
                f2.result(timeout=8)
            self.assertFalse((d2 / 'handoff.fa.raw').exists())

        # Case 2: shard replaced after leader's _manifest check, before handoff
        d3, d4 = self.root / 'h3', self.root / 'h4'
        d3.mkdir(); d4.mkdir()
        p3, p4 = d3 / 'pat', d4 / 'pat'
        p3.write_text('AAAA\n'); p4.write_text('AAAA\n')
        orig_publish = tools._publish
        def mutate_shard_on_result(path, data):
            if path.name == 'result':
                shard.write_text('>1\nTTTT\n>2\nGGGG\n')
            return orig_publish(path, data)
        with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(self.runtime)), \
             patch.object(tools, '_publish', side_effect=mutate_shard_on_result), \
             ThreadPoolExecutor(2) as pool:
            f3 = pool.submit(tools.batched_rough_inputs, 'hifi', [shard], p3, d3, window=.3)
            f4 = pool.submit(tools.batched_rough_inputs, 'hifi', [shard], p4, d4, window=.3)
            for f in (f3, f4):
                with self.assertRaisesRegex(tools.RoughScanError, 'Rough scan request changed'):
                    f.result(timeout=8)
            self.assertFalse((d3 / 'handoff.fa.raw').exists())
            self.assertFalse((d4 / 'handoff.fa.raw').exists())


class InterruptionTests(unittest.TestCase):
    def wave(self, fault):
        ctx = multiprocessing.get_context('fork')
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); runtime=root/'waves'; runtime.mkdir()
            source=root/'part.fa'; source.write_text('>read\nACGT\n')
            def participant(index):
                private=root/str(index); private.mkdir(); pattern=private/'p';pattern.write_text('ACGT\n')
                os.environ['DEGAP_SCAN_RUNTIME']=str(runtime)
                try:
                    result=tools.batched_rough_inputs('hifi',[source],pattern,private,window=.7)
                    (root/f'{index}.result').write_text(str(result))
                except OSError:
                    (root/f'{index}.result').write_text('error')
            a,b=[ctx.Process(target=participant,args=(i,)) for i in (0,1)]
            a.start()
            try:
                until(lambda:len(list(runtime.rglob('*.req')))==1)
                b.start();until(lambda:len(list(runtime.rglob('*.req')))==2)
                if fault=='stopped':
                    os.kill(a.pid,signal.SIGSTOP); b.join(1.5)
                    self.assertFalse(b.is_alive()); self.assertEqual((root/'1.result').read_text(),'error')
                    os.kill(a.pid,signal.SIGCONT)
                elif fault=='killed':
                    b.kill();b.join();self.assertFalse((root/'1/part.fa.raw').exists())
                else:
                    shutil.rmtree(root/'1')  # snapshot survives; producer never writes to this path
                a.join(4);b.join(2)
                self.assertFalse(a.is_alive() or b.is_alive());self.assertEqual((root/'0.result').read_text(),'True')
                self.assertEqual((root/'0/part.fa.raw').read_bytes(),source.read_bytes())
                self.assertFalse(list(runtime.rglob('wave-*')))
                if fault=='withdrawn': self.assertEqual((root/'1.result').read_text(),'error')
            finally:
                for p in (a,b):
                    if p.pid and p.is_alive(): p.kill();p.join()

    def test_stopped_wave_leader(self): self.wave('stopped')
    def test_dead_wave_follower(self): self.wave('killed')
    def test_withdrawn_wave_follower(self): self.wave('withdrawn')

    def test_collect_waves_closes_pin_before_rmtree_and_tolerates_enotempty(self):
        import errno
        with tempfile.TemporaryDirectory() as tmp:
            queue = Path(tmp) / 'queue'
            wave = queue / 'wave-abc123'
            wave.mkdir(parents=True)
            pin = wave / 'member.pin'
            pin.write_text('')
            (queue / 'open').write_text(wave.name)
            real_rmtree = shutil.rmtree
            seen = []

            def nfs_strict_rmtree(path, *args, **kwargs):
                # Emulate NFS silly-rename failure if caller still holds a lock on member.pin.
                with pin.open('a') as probe:
                    try:
                        import fcntl
                        fcntl.flock(probe, fcntl.LOCK_EX | fcntl.LOCK_NB)
                        fcntl.flock(probe, fcntl.LOCK_UN)
                    except BlockingIOError as exc:
                        raise OSError(errno.ENOTEMPTY, 'Directory not empty', str(path)) from exc
                seen.append(Path(path))
                return real_rmtree(path, *args, **kwargs)

            with patch.object(tools.shutil, 'rmtree', side_effect=nfs_strict_rmtree):
                tools._collect_waves(queue)
            self.assertEqual(seen, [wave])
            self.assertFalse(wave.exists())
            self.assertFalse((queue / 'open').exists())

            # Also verify a transient ENOTEMPTY from another process does not raise out of GC.
            wave2 = queue / 'wave-busy99'
            wave2.mkdir(parents=True)
            (wave2 / 'm.pin').write_text('')
            with patch.object(
                tools.shutil, 'rmtree',
                side_effect=OSError(errno.ENOTEMPTY, 'Directory not empty', str(wave2)),
            ):
                tools._collect_waves(queue)
            self.assertTrue(wave2.exists())

    def test_bounded_wave_fanout_and_spool(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);part=root/'part';part.write_text('>r\nACGT\n');p=root/'p';p.write_bytes(b'ACGT\n')
            req=dict(patterns=str(p), private=str(root),pattern_sha256=tools.hashlib.sha256(p.read_bytes()).hexdigest())
            self.assertFalse(tools._rough_wave(tools._manifest([part]),[req],scratch=2))
            self.assertFalse(tools._rough_wave(tools._manifest([part]),[{}]*(tools.MAX_MEMBERS+1)))

    def test_oversized_manifest_skips_pure_python_rough_wave(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            runtime = root / 'runtime'
            runtime.mkdir()
            part = root / 'chunk.fa'
            part.write_text('>r1\n' + 'ACGT' * 64 + '\n')
            pat = root / 'kmers.txt'
            pat.write_bytes(b'ACGTACGT\n')
            priv1 = root / 'p1'; priv1.mkdir()
            priv2 = root / 'p2'; priv2.mkdir()
            manifest = tools._manifest([part])
            req = dict(patterns=str(pat), private=str(priv1))
            with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(runtime), DEGAP_BATCH_SCAN_MAX_BYTES='64'), \
                    patch.object(tools, '_rough_wave', wraps=tools._rough_wave) as wave:
                self.assertFalse(tools._rough_wave(manifest, [req]))
                with ThreadPoolExecutor(2) as pool:
                    res = list(pool.map(
                        lambda d: tools.batched_rough_inputs('hifi', [part], pat, d, window=.2),
                        (priv1, priv2),
                    ))
                self.assertEqual(res, [False, False])
                # Only the direct _rough_wave assertion above ran; batched_rough_inputs bailed out before queueing.
                self.assertEqual(wave.call_count, 1)
            with patch.dict(os.environ, DEGAP_SCAN_RUNTIME=str(runtime), DEGAP_BATCH_SCAN_MAX_BYTES='0'):
                self.assertFalse(tools.batched_rough_inputs('hifi', [part], pat, priv1, window=.1))

    def test_abrupt_gap_worker_shell_is_drained(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);d=root/'03.gap_filling'/'job';d.mkdir(parents=True)
            (d/'run.sh').write_text('echo $$ > child; kill -KILL "$PPID"; sleep .6; touch orphan-output\n')
            (d.parent/'job_manager_config.json').write_text(json.dumps(dict(jobs=[dict(chromosome='chr',gap_id=1,
                direction='bidirectional',job_name='job',job_dir=str(d))])))
            with self.assertRaisesRegex(RuntimeError,'Broken worker pool'):
                JobExecutor(root,workers=1,total_cpu=1).execute_jobs()
            self.assertFalse(Path('/proc',(d/'child').read_text().strip()).exists());time.sleep(.65)
            self.assertFalse((d/'orphan-output').exists())

    def test_abrupt_tel_worker_cancels_other_group_and_queue(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);running=root/'running';later=root/'admitted'
            def endpoint(i):
                if i==0:
                    until(lambda:running.exists() and running.stat().st_size); os._exit(7)
                if i==1:
                    subprocess.run(['sh','-c',f'echo $$ > {running}; exec sleep 15'],check=True)
                else: later.touch()
            start=time.monotonic()
            with self.assertRaisesRegex(RuntimeError,'Broken worker pool'):
                tel._map_ends(endpoint,[(0,),(1,),(2,)],2,4)
            self.assertLess(time.monotonic()-start,5)
            self.assertFalse(Path('/proc', running.read_text().strip()).exists());self.assertFalse(later.exists())
