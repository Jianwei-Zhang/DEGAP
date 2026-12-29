"""Standalone JobExecutor admission; the native assembler is never invoked."""
import fcntl
import multiprocessing
import os
import shlex
import signal
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace as NS
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
import DirectBridge as db
import GapFillerClass  # legacy import order
import ResourceLeaseClient as leases
from AutoGapfillerPart3 import JobExecutor
from FindExtensionContigs import FindExtensionContigs, hifiasm_peak_bytes

GIB = 1 << 30


class StandaloneAssemblyTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        configs = self.root / '03.gap_filling'
        configs.mkdir()
        (configs / 'job_manager_config.json').write_text('{"jobs":[]}')
        self.fa = self.root / 'reads.fa'
        self.fa.write_text('>a\nACGT\n>b\nTGCA\n')
        self.ctx = multiprocessing.get_context('fork')  # same model as OwnedJobs
        env = patch.dict(os.environ, {}, clear=True)
        env.start()
        self.addCleanup(env.stop)

    def worker_env(self, workers, runtime, *, cpu=True):
        executor = JobExecutor(self.root, workers=workers, total_cpu=workers * 2 if cpu else None)
        executor.runtime_dir = str(runtime)
        executor._publish_remaining(workers)
        return executor._worker_env()

    def assemble(self, idx, launch):
        obj = FindExtensionContigs.__new__(FindExtensionContigs)
        obj.data_type, obj.strict_tools = 'hifi', True
        elongation = NS(roundDir=str(self.root / str(idx)), base=NS(thread=2))
        obj.extensionReads = NS(roundInput=NS(elongation=elongation), extensionReads=str(self.fa))
        obj.prepareHifiasmReads = lambda: str(self.fa)
        with patch('builtins.print'), patch('shutil.which', return_value='/fixture/hifiasm'), \
             patch('subprocess.Popen', side_effect=AssertionError('no native launch')), \
             patch('subprocess.run', side_effect=launch), leases.assembly_headroom(obj.extensionReads):
            obj.hifiasm()

    def wave(self, workers, gib, expected):
        # Hold the first cohort in subprocess.run until *every* process has
        # attempted admission. No dependence on scheduling or mapper timings.
        counts = self.ctx.Array('i', 4)  # checked, live, peak, launches
        checked, full, release = (self.ctx.Event() for _ in range(3))

        def worker(idx):
            first = True

            def available():
                nonlocal first
                if first:
                    first = False
                    with counts.get_lock():
                        counts[0] += 1
                        if counts[0] == workers:
                            checked.set()
                return gib * GIB

            def launch(cmd, *, pass_fds, **kwargs):
                fd, = pass_fds
                self.assertEqual(int(os.pread(fd, 64, 0)), hifiasm_peak_bytes([self.fa]))
                with counts.get_lock():
                    counts[1] += 1
                    counts[2] = max(counts[2], counts[1])
                    counts[3] += 1
                    if counts[1] == expected:
                        full.set()
                try:
                    self.assertTrue(release.wait(15))
                    argv = shlex.split(cmd)
                    Path(argv[argv.index('-o') + 1] + '.p_ctg.gfa').write_text('S\tfixture\tACGT\n')
                    return subprocess.CompletedProcess(cmd, 0, '', '')
                finally:
                    with counts.get_lock():
                        counts[1] -= 1

            with patch.object(db, '_available_memory_bytes', available):
                self.assemble(f'{workers}-{gib}-{idx}', launch)

        with leases.job_runtime('test-assembly-') as runtime, \
             patch.dict(os.environ, self.worker_env(workers, runtime)):
            jobs = [self.ctx.Process(target=worker, args=(idx,)) for idx in range(workers)]
            try:
                for job in jobs:
                    job.start()
                self.assertTrue(checked.wait(10), counts[:])
                self.assertTrue(full.wait(10), counts[:])
                self.assertEqual(counts[:], [workers, expected, expected, expected])
                release.set()
                for job in jobs:
                    job.join(10)
                    self.assertEqual(job.exitcode, 0)
                self.assertEqual(counts[:], [workers, 0, expected, workers])
                self.assertEqual(len(list((Path(runtime) / 'assembly-slots').iterdir())), expected)
            finally:
                release.set()
                for job in jobs:
                    if job.is_alive():
                        job.kill()
                    if job.pid:
                        job.join()
                    job.close()
        self.assertFalse(Path(runtime).exists())

    def test_wide_worker_matrix(self):
        # Each tiny input costs just over 16 GiB; ten would exceed 80% of 200.
        for workers in (6, 8, 12):
            for gib, limit in ((24, 1), (64, 3), (200, 9)):
                with self.subTest(workers=workers, gib=gib):
                    self.wave(workers, gib, min(workers, limit))

    def test_mixed_peaks_live_headroom_and_extra_threads(self):
        env = self.worker_env(8, self.root)
        with patch.dict(os.environ, env), patch.object(db, '_available_memory_bytes', return_value=64 * GIB) as ram, \
             patch.object(leases.time, 'sleep', side_effect=RuntimeError('would wait')):
            with leases.standalone_assembly(34 * GIB, 6) as fds:
                # Four extra threads add 1 GiB. 35+16 fits, 35+17 does not.
                self.assertEqual(int(os.pread(fds[0], 64, 0)), 35 * GIB)
                with leases.standalone_assembly(16 * GIB, 2):
                    pass
                with self.assertRaisesRegex(RuntimeError, 'would wait'):
                    with leases.standalone_assembly(17 * GIB, 2):
                        self.fail('oversubscribed')
                ram.return_value = 24 * GIB
                with self.assertRaisesRegex(RuntimeError, 'would wait'):
                    with leases.standalone_assembly(16 * GIB, 2):
                        self.fail('ignored reduced headroom')

    def test_failed_launch_unknown_ram_and_cancellation(self):
        env = self.worker_env(8, self.root, cpu=False)
        self.assertNotIn('DEGAP_GAP_BUDGET', env)
        with patch.dict(os.environ, env), patch.object(db, '_available_memory_bytes', return_value=0), \
             patch.object(leases.time, 'sleep', side_effect=AssertionError('stranded slot')):
            with self.assertRaisesRegex(RuntimeError, 'fixture launch failed'):
                self.assemble('failed', RuntimeError('fixture launch failed'))
            with leases.standalone_assembly(80 * GIB, 2):  # isolated progress
                with patch.object(leases.time, 'sleep', side_effect=RuntimeError('would wait')), \
                     self.assertRaisesRegex(RuntimeError, 'would wait'):
                    with leases.standalone_assembly(16 * GIB, 2):
                        self.fail('unknown headroom admitted a second assembler')
                (self.root / 'cancel').touch()
                with self.assertRaisesRegex(leases.AssemblyAdmissionError, 'cancelled'):
                    with leases.standalone_assembly(16 * GIB, 2):
                        self.fail('launched after cancellation')

    def test_invalid_live_peak_fails_closed_but_stale_data_is_reusable(self):
        with patch.dict(os.environ, self.worker_env(8, self.root)), \
             patch.object(db, '_available_memory_bytes', return_value=200 * GIB):
            with leases.standalone_assembly(16 * GIB, 2) as fds:
                os.ftruncate(fds[0], 0)
                with self.assertRaises(leases.AssemblyAdmissionError):
                    with leases.standalone_assembly(16 * GIB, 2):
                        self.fail('ignored a malformed active reservation')
            with leases.standalone_assembly(16 * GIB, 2) as fds:
                self.assertEqual(int(os.pread(fds[0], 64, 0)), 16 * GIB)

    def test_sigkill_before_launch_reclaims_slot(self):
        ready = self.ctx.Event()

        def hold():
            with leases.standalone_assembly(16 * GIB, 2):
                ready.set()
                signal.pause()

        with patch.dict(os.environ, self.worker_env(8, self.root)), \
             patch.object(db, '_available_memory_bytes', return_value=24 * GIB):
            proc = self.ctx.Process(target=hold)
            proc.start()
            try:
                self.assertTrue(ready.wait(5))
            finally:
                proc.kill()
                proc.join()
                proc.close()
            with patch.object(leases.time, 'sleep', side_effect=AssertionError('stranded slot')), \
                 leases.standalone_assembly(16 * GIB, 2):
                pass

    def test_inherited_lock_outlives_launcher_fd(self):
        # A harmless child keeps the slot until it exits, even when its
        # launching context has closed its own descriptor.
        with patch.dict(os.environ, self.worker_env(8, self.root)), \
             patch.object(db, '_available_memory_bytes', return_value=24 * GIB):
            with leases.standalone_assembly(16 * GIB, 2) as fds:
                cmd = shlex.join([sys.executable, '-c', 'import sys; sys.stdin.read()'])
                child = subprocess.Popen(cmd, shell=True, pass_fds=fds, stdin=subprocess.PIPE)
            try:
                with (self.root / 'assembly-slots' / '0').open('r+b') as slot:
                    with self.assertRaises(BlockingIOError):
                        fcntl.flock(slot, fcntl.LOCK_EX | fcntl.LOCK_NB)
            finally:
                child.communicate(timeout=5)
            self.assertEqual(child.returncode, 0)
            with patch.object(leases.time, 'sleep', side_effect=AssertionError('stranded slot')), \
                 leases.standalone_assembly(16 * GIB, 2):
                pass

    def test_cli_and_broker_bypass_local_slots(self):
        with patch.object(db, '_available_memory_bytes', side_effect=AssertionError('unexpected local admission')):
            with leases.standalone_assembly(16 * GIB, 2) as fds:
                self.assertEqual(fds, ())
            os.environ['CGAT_RESOURCE_BROKER'] = '/fixture/broker'
            self.assertNotIn('DEGAP_ASSEMBLY_RUNTIME', self.worker_env(8, self.root))
            os.environ['DEGAP_ASSEMBLY_RUNTIME'] = str(self.root)
            with leases.standalone_assembly(16 * GIB, 2) as fds:
                self.assertEqual(fds, ())
            self.assertFalse((self.root / 'assembly-slots').exists())

    def test_missing_readonly_and_flock_errors_fail_closed_and_noncontiguous_slots_safe(self):
        import errno
        with patch.object(db, '_available_memory_bytes', return_value=200 * GIB):
            # Missing runtime directory fails closed.
            with patch.dict(os.environ, {'DEGAP_ASSEMBLY_RUNTIME': str(self.root / 'missing')}):
                with self.assertRaises(leases.AssemblyAdmissionError):
                    with leases.standalone_assembly(16 * GIB, 2):
                        self.fail('admitted with missing runtime dir')

            # Read-only runtime directory fails closed (skip if running as root).
            if os.geteuid() != 0:
                ro = self.root / 'readonly'
                ro.mkdir(mode=0o500)
                self.addCleanup(lambda: ro.chmod(0o700))
                with patch.dict(os.environ, {'DEGAP_ASSEMBLY_RUNTIME': str(ro)}):
                    with self.assertRaises(leases.AssemblyAdmissionError):
                        with leases.standalone_assembly(16 * GIB, 2):
                            self.fail('admitted with read-only runtime dir')

            # NFS/filesystem flock failures (ENOLCK / EOPNOTSUPP) fail closed.
            for err in (errno.ENOLCK, errno.EOPNOTSUPP):
                with patch.dict(os.environ, self.worker_env(8, self.root)), \
                     patch('fcntl.flock', side_effect=OSError(err, 'lock unsupported')):
                    with self.assertRaises(leases.AssemblyAdmissionError):
                        with leases.standalone_assembly(16 * GIB, 2):
                            self.fail('admitted despite flock error')

            # Non-contiguous live slot file ('1' locked with no '0') must not collide.
            nc = self.root / 'noncontig'
            slots = nc / 'assembly-slots'
            slots.mkdir(parents=True)
            with (slots / '1').open('a+b') as held:
                fcntl.flock(held, fcntl.LOCK_EX | fcntl.LOCK_NB)
                held.write(str(16 * GIB).encode('ascii'))
                held.flush()
                with patch.dict(os.environ, {'DEGAP_ASSEMBLY_RUNTIME': str(nc)}):
                    with leases.standalone_assembly(16 * GIB, 2) as fds:
                        self.assertEqual(int(os.pread(fds[0], 64, 0)), 16 * GIB)

            # Body TimeoutExpired / OSError must propagate unchanged and release slot.
            with patch.dict(os.environ, self.worker_env(8, self.root)), \
                 patch.object(leases.time, 'sleep', side_effect=AssertionError('stranded slot')):
                for body_exc in (subprocess.TimeoutExpired('hifiasm', 3600), OSError(errno.ENOENT, 'missing')):
                    with self.assertRaises(type(body_exc)):
                        with leases.standalone_assembly(16 * GIB, 2):
                            raise body_exc
                with leases.standalone_assembly(16 * GIB, 2):
                    pass
