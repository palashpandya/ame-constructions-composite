"""Shared helpers for the check scripts."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import resource
import sys
import time
from contextlib import contextmanager

from .._paths import DATA, RESULTS, SUMS_FILE, rel

PASS, FAIL, NOT_RUN = 'PASS', 'FAIL', 'NOT RUN'


def parse_args(description, extra=None):
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument('--full', action='store_true', help='run the full (slow) version')
    ap.add_argument('--workers', type=int, default=int(os.environ.get('MP_WORKERS', '4')),
                    help='parallel worker processes (default $MP_WORKERS or 4)')
    if extra:
        extra(ap)
    return ap.parse_args()


def environment():
    import numpy
    import scipy
    return dict(python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__,
                platform=platform.system())


def combine(statuses):
    """FAIL dominates; PASS if any part passed and none failed; else NOT RUN."""
    statuses = list(statuses)
    if FAIL in statuses:
        return FAIL
    if PASS in statuses:
        return PASS
    return NOT_RUN


class Result:
    """Collects named sub-checks and writes results/<name>.json."""

    def __init__(self, name, args):
        self.name = name
        self.mode = 'full' if getattr(args, 'full', False) else 'fast'
        self.start = time.perf_counter()
        self.parts = {}
        self.data = {}

    def part(self, key, status, **info):
        self.parts[key] = dict(status=status, **info)
        print(f'  [{status}] {key}' + (f": {info.get('summary')}" if info.get('summary') else ''), flush=True)
        return status

    def finish(self):
        status = combine(p['status'] for p in self.parts.values())
        seconds = time.perf_counter() - self.start
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        child = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        out = dict(check=self.name, mode=self.mode, status=status, seconds=round(seconds, 1),
                   peak_rss_mib=round(max(peak, child) / 1024, 1), environment=environment(),
                   parts=self.parts, **self.data)
        RESULTS.mkdir(exist_ok=True)
        suffix = '' if self.mode == 'fast' else '_full'
        path = RESULTS / f'{self.name}{suffix}.json'
        path.write_text(json.dumps(out, indent=1, default=str) + '\n')
        print(f'{status}: {self.name} ({self.mode}) in {seconds:.1f} s -> {rel(path)}', flush=True)
        return 0 if status != FAIL else 1


@contextmanager
def timed(label):
    t = time.perf_counter()
    yield
    print(f'    {label}: {time.perf_counter() - t:.1f} s', flush=True)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def data_files():
    return sorted(p for p in DATA.rglob('*') if p.is_file() and p != SUMS_FILE and
                  'kitamura' not in p.relative_to(DATA).parts and p.suffix in ('.jsonl', '.json', '.txt', '.gz'))


def write_sums():
    sums = {p.relative_to(DATA).as_posix(): sha256(p) for p in data_files()}
    SUMS_FILE.write_text(json.dumps(sums, indent=1, sort_keys=True) + '\n')
    return sums


def single_thread_env():
    for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ.setdefault(k, '1')


def pool(workers):
    import multiprocessing as mp
    return mp.get_context('fork' if sys.platform.startswith('linux') else 'spawn').Pool(workers)
