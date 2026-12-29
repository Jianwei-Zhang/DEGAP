"""Synthetic controller files and mapper dispatch only; no native workloads."""
import errno
import os
import sys
import threading
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
import DirectBridge as db
import ResourceLeaseClient as leases


GIB = 1 << 30
HOST = 298 * GIB
V1 = "/sys/fs/cgroup/memory"
BATCH = V1 + "/batch"
JOB = BATCH + "/container_123_rg0_00000000_e01"
LIMIT = "/memory.limit_in_bytes"
USED = "/memory.usage_in_bytes"


class MemoryTests(unittest.TestCase):
    def setUp(self):
        self.files = {
            "/proc/meminfo": f"MemAvailable: {HOST // 1024} kB\n",
            "/proc/self/cgroup": "2:memory:/batch/container_123_rg0_00000000_e01\n",
            V1 + LIMIT: "9223372036854771712",
            # No root usage: the unlimited sentinel must bypass usage entirely.
        }
        self.denied = {BATCH + LIMIT: PermissionError(errno.EACCES, "Permission denied")}

        def is_file(path):
            if str(path) in self.denied:
                raise self.denied[str(path)]
            return str(path) in self.files

        def read(path):
            value = self.files[str(path)]
            if isinstance(value, Exception):
                raise value
            return value

        for p in (patch.dict(os.environ, {}, clear=True), patch.object(Path, "is_file", is_file),
                  patch.object(Path, "read_text", read)):
            p.start()
            self.addCleanup(p.stop)

    def test_v1_hidden_parent_preserves_host_but_checks_child_and_root(self):
        self.assertEqual(db._available_memory_bytes(), HOST)
        self.files.update({JOB + LIMIT: str(12 * GIB), JOB + USED: str(5 * GIB)})
        self.assertEqual(db._available_memory_bytes(), 7 * GIB)
        self.files.update({V1 + LIMIT: str(16 * GIB), V1 + USED: str(13 * GIB)})
        self.assertEqual(db._available_memory_bytes(), 3 * GIB)
        os.environ["GPM_JOB_MEMORY_LIMIT_BYTES"] = str(2 * GIB)
        self.assertEqual(db._available_memory_bytes(), 2 * GIB)

    def test_v2_read_errors_are_local_but_unexpected_io_fails_closed(self):
        root = "/sys/fs/cgroup"
        self.files.update({
            "/proc/self/cgroup": "0::/group/child\n",
            root + "/memory.max": "max",
            root + "/group/memory.max": PermissionError(),
            root + "/group/child/memory.max": str(10 * GIB),
            root + "/group/child/memory.current": str(2 * GIB),
        })
        self.assertEqual(db._available_memory_bytes(), 8 * GIB)
        for code in (errno.EPERM, errno.ENOENT, errno.EACCES, errno.EIO):
            with self.subTest(phase="limit", code=code):
                self.files[root + "/group/memory.max"] = OSError(code, "read")
                self.assertEqual(db._available_memory_bytes(), 0 if code == errno.EIO else 8 * GIB)
        # Once a finite ancestor limit is observed, unreadable usage must fail closed
        # rather than discarding the tighter 3 GiB cap; only vanished (ENOENT) skips.
        self.files[root + "/group/memory.max"] = str(3 * GIB)
        for code in (errno.EPERM, errno.ENOENT, errno.EACCES, errno.EIO):
            with self.subTest(phase="usage", code=code):
                self.files[root + "/group/memory.current"] = OSError(code, "read")
                self.assertEqual(db._available_memory_bytes(), 8 * GIB if code == errno.ENOENT else 0)

    def test_memory_stat_permission_denied_is_conservative_and_reclaimable_bounded(self):
        self.files.update({
            JOB + LIMIT: str(12 * GIB),
            JOB + USED: str(5 * GIB),
            JOB + "/memory.stat": PermissionError(errno.EACCES, "denied"),
        })
        self.assertEqual(db._available_memory_bytes(), 7 * GIB)
        # Reclaimable file cache exceeding usage must never inflate headroom above limit.
        self.files[JOB + "/memory.stat"] = f"total_inactive_file {20 * GIB}\n"
        self.assertEqual(db._available_memory_bytes(), 12 * GIB)

    def test_container_namespace_root_cap_with_missing_host_subpath(self):
        self.files.pop(V1 + LIMIT)
        self.denied.clear()
        self.files.update({
            V1 + LIMIT: str(6 * GIB),
            V1 + USED: str(1 * GIB),
        })
        self.assertEqual(db._available_memory_bytes(), 5 * GIB)

    def test_corrupt_readable_child_still_fails_closed(self):
        for limit, used in (("broken", "0"), ("1_000", "0"), ("1000", "?"), ("1000", "-1")):
            with self.subTest(limit=limit, used=used):
                self.files.update({JOB + LIMIT: limit, JOB + USED: used})
                self.assertEqual(db._available_memory_bytes(), 0)

    def test_declared_caps_with_hidden_parent(self):
        caps = (
            {"GPM_JOB_MEMORY_LIMIT_BYTES": str(8 * GIB)},
            {"GPM_REFINEMENT_MEMORY_BYTES": str(8 * GIB)},
            {"SLURM_MEM_PER_NODE": "8192"},
            {"SLURM_MEM_PER_NODE": "0", "SLURM_MEM_PER_CPU": "2048", "SLURM_CPUS_ON_NODE": "4"},
            {"SLURM_MEM_PER_CPU": "2048", "SLURM_CPUS_ON_NODE": "4"},
            {"LSB_DJOB_MEMLIMIT": str(8 * GIB // 1024)},
            {"LSB_DJOB_MEMLIMIT": str(8 * GIB // 1024), "LSF_UNIT_FOR_LIMITS": ""},
            {"LSB_DJOB_MEMLIMIT": "8192", "LSF_UNIT_FOR_LIMITS": "mb"},
            {"LSB_DJOB_MEMLIMIT": "8", "LSF_UNIT_FOR_LIMITS": "GB"},
            {"PBS_JOB_MEMORY_LIMIT_BYTES": str(8 * GIB)},
            {"SGE_JOB_MEMORY_LIMIT_BYTES": str(8 * GIB)},
        )
        for env in caps:
            with self.subTest(env=env), patch.dict(os.environ, env):
                self.assertEqual(db._declared_memory_cap_bytes(env), 8 * GIB)
                self.assertEqual(db._available_memory_bytes(), 8 * GIB)

    def test_declared_cap_scheduler_edge_cases(self):
        # SLURM_MEM_PER_NODE=0 means unlimited, never 0 bytes.
        with patch.dict(os.environ, {"SLURM_MEM_PER_NODE": "0"}):
            self.assertIsNone(db._declared_memory_cap_bytes())
            self.assertEqual(db._available_memory_bytes(), HOST)
        # SLURM_MEM_PER_CPU without valid SLURM_CPUS_ON_NODE bounds conservatively to 1 CPU.
        for cpus_env in ({}, {"SLURM_CPUS_ON_NODE": ""}, {"SLURM_CPUS_ON_NODE": "0"}, {"SLURM_CPUS_ON_NODE": "bad"}):
            env = {"SLURM_MEM_PER_CPU": "2048", **cpus_env}
            with self.subTest(env=env), patch.dict(os.environ, env):
                self.assertEqual(db._declared_memory_cap_bytes(env), 2 * GIB)
                self.assertEqual(db._available_memory_bytes(), 2 * GIB)
        # Unknown LSF_UNIT_FOR_LIMITS with an active LSB_DJOB_MEMLIMIT fails closed.
        with patch.dict(os.environ, {"LSB_DJOB_MEMLIMIT": "8", "LSF_UNIT_FOR_LIMITS": "BOGUS"}):
            self.assertEqual(db._declared_memory_cap_bytes(), 0)
            self.assertEqual(db._available_memory_bytes(), 0)

    def test_tightest_cap_even_without_cgroup_membership(self):
        self.files["/proc/self/cgroup"] = FileNotFoundError()
        os.environ["GPM_JOB_MEMORY_LIMIT_BYTES"] = str(400 * GIB)
        self.assertEqual(db._available_memory_bytes(), HOST)
        os.environ.update(SLURM_MEM_PER_NODE="16384", GPM_REFINEMENT_MEMORY_BYTES=str(6 * GIB))
        self.assertEqual(db._available_memory_bytes(), 6 * GIB)
        for key in ("GPM_JOB_MEMORY_LIMIT_BYTES", "GPM_REFINEMENT_MEMORY_BYTES"):
            for value in ("", "0", "-10", "1.2", "32G", "1_000"):
                with self.subTest(key=key, value=value), patch.dict(os.environ, {key: value}):
                    self.assertEqual(db._available_memory_bytes(), 0)

    def test_round_threads_lends_to_survivor_and_observes_cap(self):
        self.files["budget"] = "36 9 1"
        os.environ["DEGAP_GAP_BUDGET"] = "budget"
        self.assertEqual(leases.round_threads(4), 36)
        os.environ["GPM_JOB_MEMORY_LIMIT_BYTES"] = str(2 * GIB)
        self.assertEqual(leases.round_threads(4), 8)
        self.files[JOB + LIMIT] = "bad"
        self.assertEqual(leases.round_threads(4), 4)


class ChunkWaveTests(unittest.TestCase):
    def wave(self, available, workers, *, budget=36, count=36, query_bytes=1):
        jobs = [(str(i), "target", "query", f"out{i}", "asm20", ("-c",)) for i in range(count)]
        # Force the first cohort to overlap, so these are simultaneous CPU
        # shares, not a count of sequential calls to the mapper.
        ready = threading.Barrier(workers, timeout=10)
        lock = threading.Lock()
        launches = []

        def launch(job, cpu, broker, **kwargs):
            with lock:
                first = len(launches) < workers
                launches.append((cpu, db._chunk_ram_reserved))
            if first:
                ready.wait()

        with patch.object(db, "_available_memory_bytes", return_value=available), \
             patch.object(db, "_stat_file_bytes", side_effect=lambda path: query_bytes if path == "query" else 1), \
             patch.object(db, "_available_scratch_bytes", return_value=1 << 50), \
             patch.object(db, "_run_minimap2_job", side_effect=launch):
            db._run_minimap2_wave(jobs, budget, is_chunked=True, pre_reserved=True)
            self.assertEqual(len(launches), count)
            self.assertEqual(db._chunk_ram_reserved, 0)
            cpus = [cpu for cpu, _ in launches[:workers]]
            required = sum(max(db._CHUNK_WORKER_RAM, db._estimate_minimap2_peak_bytes(
                "target", "query", cpu, extra_args=("-c",))) for cpu in cpus)
            self.assertEqual({reserved for _, reserved in launches}, {required})
            self.assertLessEqual(required, available * 4 // 5)
            return sorted(cpus)

    def test_one_admitted_worker_can_use_full_budget(self):
        self.assertEqual(self.wave(8 * GIB, 1, query_bytes=512 << 20), [36])

    def test_tight_memory_limits_threads_above_worker_floor(self):
        for count in (1, 4):
            with self.subTest(count=count):
                cpus = self.wave(8 * GIB, 1, budget=72, count=count, query_bytes=512 << 20)
                self.assertEqual(cpus, [49])

    def test_parallel_wave_saturates_budget(self):
        self.assertEqual(self.wave(HOST, 18), [2] * 18)
        self.assertEqual(self.wave(10 * GIB, 2, budget=37), [18, 19])

    def test_low_ram_high_cpu_container_clamps_to_single_thread(self):
        jobs = [(str(i), "target", "query", f"out{i}", "asm20", ("-c",)) for i in range(4)]
        for avail in (2 * GIB, 4 * GIB):
            for count in (1, 4):
                launches = []
                with self.subTest(avail=avail, count=count), \
                     patch.object(db, "_available_memory_bytes", return_value=avail), \
                     patch.object(db, "_stat_file_bytes", side_effect=lambda path: (512 << 20) if path == "query" else 1), \
                     patch.object(db, "_available_scratch_bytes", return_value=1 << 50), \
                     patch.object(db, "_run_minimap2_job", side_effect=lambda job, cpu, broker, **kw: launches.append(cpu)):
                    db._run_minimap2_wave(jobs[:count], 72, is_chunked=True, pre_reserved=True)
                self.assertEqual(launches, [1] * count)
                self.assertEqual(db._chunk_ram_reserved, 0)

    def test_wide_worker_reservation_reduces_next_wave_capacity(self):
        job = ("attempt", "target", "query", "out", "asm20", ("-c",))
        with patch.object(db, "_available_memory_bytes", return_value=15 * GIB), \
             patch.object(db, "_stat_file_bytes", side_effect=lambda path: 512 << 20 if path == "query" else 1):
            first, held = db._reserve_chunk_workers([job], 36, None)
            try:
                self.assertEqual(first, [36])
                self.assertTrue(4 * GIB < held <= 6 * GIB)
                second, more = db._reserve_chunk_workers([job] * 4, 36, None)
                try:
                    self.assertEqual(second, [36])
                    self.assertLessEqual(held + more, 12 * GIB)
                finally:
                    db._release_chunk_workers(more)
            finally:
                db._release_chunk_workers(held)
        self.assertEqual(db._chunk_ram_reserved, 0)


if __name__ == "__main__":
    unittest.main()
