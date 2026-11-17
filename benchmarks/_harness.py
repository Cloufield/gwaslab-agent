"""Timing and peak-memory helpers for the §7.1 accelerator benchmarks.

Peak memory is the highest process footprint seen while the call runs minus the footprint
just before it, sampled every millisecond from a background thread. tracemalloc cannot see
polars/Arrow allocations (Rust allocator), so the footprint comes from the OS:
``phys_footprint`` on macOS (what Activity Monitor shows; excludes clean file-backed pages
such as a memory-mapped input file) and ``VmRSS`` on Linux.
"""

from __future__ import annotations

import ctypes
import ctypes.util
import gc
import sys
import threading
import time

if sys.platform == "darwin":
    _libc = ctypes.CDLL(ctypes.util.find_library("c"))
    _TASK_VM_INFO = 22
    _task_self = ctypes.c_uint.in_dll(_libc, "mach_task_self_")

    def footprint() -> int:
        buf = (ctypes.c_uint32 * 128)()
        count = ctypes.c_uint32(128)
        _libc.task_info(_task_self, _TASK_VM_INFO, buf, ctypes.byref(count))
        raw = bytes(buf)
        return int.from_bytes(raw[144:152], "little")  # task_vm_info.phys_footprint
else:  # pragma: no cover - Linux
    def footprint() -> int:
        with open("/proc/self/status") as fh:
            for line in fh:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1]) * 1024
        return 0


class PeakSampler:
    """Context manager recording the peak footprint increase over the starting value."""

    def __init__(self, interval: float = 0.001):
        self.interval = interval
        self.peak = 0
        self._stop = threading.Event()

    def _run(self):
        while not self._stop.is_set():
            v = footprint()
            if v > self.peak:
                self.peak = v
            time.sleep(self.interval)

    def __enter__(self):
        gc.collect()
        self.start = footprint()
        self.peak = self.start
        self._thread = threading.Thread(target=self._run, daemon=True)
        self._thread.start()
        return self

    def __exit__(self, *exc):
        self._stop.set()
        self._thread.join()
        v = footprint()
        if v > self.peak:
            self.peak = v

    @property
    def delta(self) -> int:
        return self.peak - self.start


def measure(fn, repeat: int = 1):
    """Run ``fn`` ``repeat`` times; return (best seconds, peak delta bytes of the first run, result)."""
    times = []
    peak = None
    result = None
    for i in range(repeat):
        result = None
        gc.collect()
        with PeakSampler() as s:
            t = time.perf_counter()
            result = fn()
            times.append(time.perf_counter() - t)
        if peak is None:
            peak = s.delta
    return min(times), peak, result
