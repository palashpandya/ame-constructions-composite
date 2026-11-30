"""Regenerate records with the blind constructor and compare G, B, H, C exactly.

fast: all 100 N=7 attempts and N=9 seed-507 attempts 0, 1, 2, 9, 10.
full: every attempt of every run in data/construction_runs.json (including the
      bounded-search misses, which must be reproduced as misses).
"""
from __future__ import annotations

import json
import time

from .._paths import RUNS_FILE
from ..constructor import propose
from ..records import load_records
from .common import FAIL, PASS, Result, parse_args, pool, single_thread_env

FAST_N9 = (0, 1, 2, 9, 10)


def _one(job):
    N, seed, index, maxc = job
    t = time.perf_counter()
    rec = propose(N, 6, seed, index, maxc)
    return (N, seed, index), (bool(rec.get('hits')), [rec.get(k) for k in 'GBHC']), time.perf_counter() - t


def main():
    args = parse_args(__doc__)
    single_thread_env()
    res = Result('reproduce', args)
    stored = {}
    for N in (9, 7):
        for r in load_records(N):
            stored[N, r['seed'], r['index']] = [r[k] for k in 'GBHC']
    jobs = []
    for run in json.loads(RUNS_FILE.read_text())['runs']:
        maxc = 10000
        for i in range(run['attempts']):
            if args.full or run['N'] == 7 or (run['seed'] == 507 and i in FAST_N9):
                jobs.append((run['N'], run['seed'], i, maxc))
    jobs.sort(key=lambda j: -j[0])     # slow N=9 jobs first
    with pool(args.workers) as p:
        rows = p.map(_one, jobs, chunksize=1)
    for N in (9, 7):
        sel = [r for r in rows if r[0][0] == N]
        bad = []
        for key, (hit, mats), sec in sel:
            if hit != (key in stored) or (hit and mats != stored[key]):
                bad.append(key)
        res.part(f'N{N} regeneration', FAIL if bad else PASS, attempts=len(sel),
                 hits=sum(h for _, (h, _), _ in sel), mismatched=bad,
                 attempts_run=sorted([list(k[1:]) for k, _, _ in sel]) if N == 9 else f'seed 507, 0..{len(sel)-1}',
                 cpu_seconds=round(sum(s for *_, s in sel), 1),
                 summary=f'{len(sel) - len(bad)}/{len(sel)} attempts reproduce exactly (hits and misses)')
    return res.finish()


if __name__ == '__main__':
    raise SystemExit(main())
