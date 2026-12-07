"""Standalone client for the per-run CGAT Unix socket. No persisted credentials."""
import json
import os
from pathlib import Path
import signal
import socket
import subprocess
import sys
import time


class BrokerUnavailableError(RuntimeError):
    pass


# Set only in a TelSeeker endpoint worker; the provider reads the same shared
# remaining count used by its target-batch dispatcher, not another CPU ledger.
_round_provider = None


def set_round_provider(provider):
    global _round_provider
    previous, _round_provider = _round_provider, provider
    return previous


def round_threads(default):
    """The parent publishes only decreasing counts, including queued gaps."""
    if _round_provider is not None:
        return int(_round_provider(default))
    state = os.environ.get("DEGAP_GAP_BUDGET")
    if not state:
        return int(default)
    total, slots, remaining = map(int, Path(state).read_text().split())
    return max(1, total // max(1, min(slots, remaining)))


def request(stage, attempt, cpu, peak_bytes=256 << 20):
    label = str(attempt)
    if len(label) > 512:
        import hashlib
        label = label[:430] + ':' + hashlib.sha256(os.fsencode(label)).hexdigest()
    return dict(stage=stage, attempt=label, min_cpu=1, desired_cpu=int(cpu),
                peak_bytes=peak_bytes, scratch_bytes=0, io_class="cpu_mem",
                retry_class="non_evictable")


class BrokerClient:
    def __init__(self, path, token, scope):
        self.path, self.token, self.scope = path, token, scope

    @classmethod
    def from_env(cls, env=None):
        env = os.environ if env is None else env
        if "CGAT_RESOURCE_BROKER" not in env:
            return None
        path = env["CGAT_RESOURCE_BROKER"]
        if not os.path.isabs(path) or not env.get("CGAT_RESOURCE_TOKEN") or not env.get("CGAT_RESOURCE_SCOPE"):
            raise BrokerUnavailableError("Incomplete resource broker configuration")
        return cls(path, env["CGAT_RESOURCE_TOKEN"], env["CGAT_RESOURCE_SCOPE"])

    def _rpc(self, op, **fields):
        try:
            with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as sock:
                sock.settimeout(10)
                sock.connect(self.path)
                sock.sendall(json.dumps(dict(fields, op=op, token=self.token)).encode() + b"\n")
                with sock.makefile("rb") as stream:
                    line = stream.readline(65537)
                if len(line) > 65536 or not line.endswith(b"\n"):
                    raise ValueError("incomplete response")
                response = json.loads(line)
                if not isinstance(response, dict) or "status" not in response:
                    raise ValueError("invalid response")
                return response
        except (ValueError, OSError) as exc:
            raise BrokerUnavailableError(f"Resource broker {op} failed") from exc

    def _ok(self, op, **fields):
        response = self._rpc(op, **fields)
        if response["status"] != "ok":
            raise BrokerUnavailableError(f"Resource broker refused {op}")
        return response

    def acquire(self, req_dict, *, timeout_seconds=None, poll_interval=0.25):
        deadline = None if timeout_seconds is None else time.monotonic() + timeout_seconds
        while True:
            result = self._rpc("request", **dict(req_dict, scope=self.scope, wait_seconds=0.0))
            if result["status"] == "grant":
                if (not isinstance(result.get("lease_id"), str) or not result["lease_id"] or
                        type(result.get("cpu")) is not int or type(result.get("peak_bytes")) is not int or
                        not req_dict["min_cpu"] <= result["cpu"] <= req_dict["desired_cpu"] or
                        result.get("peak_bytes", -1) < req_dict["peak_bytes"]):
                    raise BrokerUnavailableError("Invalid resource grant")
                return result
            if result["status"] != "queued":
                raise BrokerUnavailableError(f"Resource request {result['status']}: {result.get('reason', 'unknown')}")
            retry = result.get("retry_after", poll_interval)
            if not isinstance(retry, (int, float)) or retry < 0:
                raise BrokerUnavailableError("Invalid resource queue response")
            delay = max(0.01, min(5.0, retry))
            if deadline is not None:
                if time.monotonic() >= deadline:
                    raise BrokerUnavailableError("Resource grant wait timed out")
                delay = min(delay, max(0, deadline-time.monotonic()))
            time.sleep(delay)

    def started(self, lease_id, *, pid, pgid, start_ticks=None, guarded=False):
        self._ok("started", lease_id=lease_id, pid=pid, pgid=pgid, start_ticks=start_ticks,
                 **({"guarded": True} if guarded else {}))

    def finished(self, lease_id, *, status="ok", observed_peak_bytes=None):
        self._ok("finished", lease_id=lease_id, exit_status=status, observed_peak_bytes=observed_peak_bytes)

    def status(self):
        return self._ok("status")

    def cancel(self):
        return self._ok("cancel", scope=self.scope)

    def run_supervised(self, argv, *, req_dict, env=None, cwd=None, stdout=None, stderr=None, timeout=None):
        """Gate exec until PID registration. argv may bind native flags to granted CPUs."""
        linux = sys.platform.startswith('linux')
        if (linux and not Path('/proc/thread-self/children').is_file()) or (not linux and sys.platform != 'darwin'):
            raise BrokerUnavailableError('Cannot verify native process group on this platform')
        grant = self.acquire(req_dict)
        lease = grant["lease_id"]
        proc = None
        outcome = "error"
        try:
            cpu = grant["cpu"]
            command = argv(cpu) if callable(argv) else argv
            child_env = dict(os.environ if env is None else env, OMP_NUM_THREADS=str(cpu))
            print(f"[grant] stage={req_dict['stage']} attempt={req_dict['attempt']} threads={cpu} "
                  f"OMP_NUM_THREADS={cpu} lease={lease} peak_bytes={grant['peak_bytes']}", flush=True)
            # The small launcher blocks on a private pipe; even an immediate exit
            # has a verifiable /proc identity, and failed registration cannot exec.
            r, w = os.pipe()
            try:
                proc = subprocess.Popen([sys.executable, __file__, str(r), str(os.getpid()), *command], pass_fds=(r,),
                    start_new_session=True, cwd=cwd, env=child_env, stdout=stdout, stderr=stderr)
                ticks = Path(f"/proc/{proc.pid}/stat").read_text().rsplit(")", 1)[1].split()[19] if linux else None
                self.started(lease, pid=proc.pid, pgid=proc.pid, start_ticks=ticks, guarded=True)
                os.write(w, b"1")
            finally:
                os.close(r)
                os.close(w)
            deadline = None if timeout is None else time.monotonic() + timeout
            while True:
                interval = 2 if deadline is None else max(0, min(2, deadline-time.monotonic()))
                try:
                    code = proc.wait(timeout=interval)
                    break
                except subprocess.TimeoutExpired:
                    if deadline is not None and time.monotonic() >= deadline:
                        raise
                    state = self._ok("status", lease_id=lease)
                    if state.get("cancelled") or state.get("draining"):
                        raise BrokerUnavailableError("Resource broker cancelled active stage")
            state = self._ok("status", lease_id=lease)
            if state.get("cancelled") or state.get("draining"):
                raise BrokerUnavailableError("Resource broker cancelled active stage")
            outcome = "ok" if code == 0 else "error"
            return code, grant
        finally:
            if proc is not None:
                _reap_group(proc)
            self.finished(lease, status=outcome)


def _reap_group(proc):
    # No finish on an unverifiable group, including an unreaped orphan.
    if proc.poll() is None:
        # Ask the group guardian to reap descendants before it exits.
        try:
            os.kill(proc.pid, signal.SIGUSR1)
        except ProcessLookupError:
            pass
        proc.wait(timeout=10)
    deadline = time.monotonic() + 10
    while True:
        try:
            os.killpg(proc.pid, 0)
        except ProcessLookupError:
            proc.wait()
            return
        if time.monotonic() >= deadline:
            raise BrokerUnavailableError("Native process group did not drain; lease not released")
        time.sleep(.02)


def _guard(gate, parent, argv):
    # Linux subreaper only in this dedicated session leader, never in a pool
    # process. Double-forked children reparent here rather than to system init.
    linux = sys.platform.startswith('linux')
    if linux:
        import ctypes
        if ctypes.CDLL(None, use_errno=True).prctl(36, 1, 0, 0, 0) != 0:  # PR_SET_CHILD_SUBREAPER
            raise OSError(ctypes.get_errno(), "cannot supervise native descendants")
    stopping = False
    def stop(*_):
        nonlocal stopping
        stopping = True
    for sig in (signal.SIGUSR1, signal.SIGTERM, signal.SIGINT):
        signal.signal(sig, stop)
    if os.read(gate, 1) != b"1" or stopping or os.getppid() != parent:
        return 125
    os.close(gate)
    if os.path.basename(argv[0]) == "hifiasm":
        import resource
        _, hard = resource.getrlimit(resource.RLIMIT_CPU)
        limit = 7200 if hard == resource.RLIM_INFINITY else min(7200, hard)
        resource.setrlimit(resource.RLIMIT_CPU, (limit, limit))
    child = subprocess.Popen(argv)
    while not stopping and os.getppid() == parent:
        try:
            returncode = child.wait(timeout=.2)
            break
        except subprocess.TimeoutExpired:
            pass
    else:
        returncode = 125
    if not linux:
        # macOS foreground-group contract (no detached descendants). Keep the
        # leader alive while inspecting/draining: its PGID cannot be recycled.
        # The ps observer is launched outside the stage group.
        group = os.getpgrp()
        try:
            while True:
                table = subprocess.check_output(['/bin/ps', '-axo', 'pid=,pgid='],
                                                start_new_session=True, timeout=3)
                if not any(int(pid) != group and int(pgid) == group
                           for pid, pgid in (line.split() for line in table.splitlines())):
                    break
                if stopping or returncode or os.getppid() != parent:
                    os.killpg(group, signal.SIGKILL)
                time.sleep(.1)
        except BaseException:
            os.killpg(group, signal.SIGKILL)
            raise
        return returncode if returncode >= 0 else 128-returncode
    while True:
        try:
            pid, status = os.waitpid(-1, os.WNOHANG)
        except ChildProcessError:
            break
        if pid:
            if status and not returncode:
                returncode = 1
            continue
        if stopping or returncode or os.getppid() != parent:
            for pid in Path("/proc/thread-self/children").read_text().split():
                try:
                    os.kill(int(pid), signal.SIGKILL)
                except ProcessLookupError:
                    pass
        time.sleep(.02)
    return returncode if returncode >= 0 else 128-returncode


if __name__ == "__main__":
    sys.exit(_guard(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3:]))
