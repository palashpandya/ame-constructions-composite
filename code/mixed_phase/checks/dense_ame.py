"""Dense AME checks: build the full state vector and every balanced-cut reduced
density matrix, independently of the finite-field certificate.

fast: all 100 N=7 records and the Shi et al. AME(7,6) on all 35 cuts; a seeded
      random sample of 3 N=9 records (random.Random(20261109).sample over record
      ids), each on a seeded sample of 42 of its 126 cuts (listed in the results).
full: all N=7 and all 213 N=9 records, plus Kitamura's state if present.
Pass: max over cuts of ||rho_A - I/6^k||_F < 1e-12.  N=9 uses at most 3
workers (about 0.45 GB each).
"""
from __future__ import annotations

import random
import time

import numpy as np

from ..dense import all_cut_errors, balanced_cuts
from ..records import build_state, load_records
from ..reference import ReferenceMissing, kitamura_record, shi_state
from .common import FAIL, NOT_RUN, PASS, Result, parse_args, pool, single_thread_env

TOL = 1e-12
NORM_TOL = 1e-10   # | ||psi|| - 1 |, limited by summing 6^9 terms
SAMPLE_SEED, SAMPLE_SIZE, FAST_CUTS = 20261109, 3, 42


def sample_cuts(N, label, size):
    """Seeded sample of balanced cuts (all cuts when size is None)."""
    cuts = balanced_cuts(N)
    return cuts if size is None else sorted(random.Random(f'{SAMPLE_SEED}-{label}').sample(cuts, size))


def _one(rec, ncuts=None):
    t = time.perf_counter()
    psi = rec['psi'] if 'psi' in rec else build_state(rec)
    N = len(rec['G']) if 'G' in rec else rec['N']
    errs = all_cut_errors(psi, N, sample_cuts(N, rec['id'], ncuts))
    norm = float(np.sqrt(np.sum(np.abs(psi) ** 2, dtype=np.float64)))   # pairwise summation
    return rec["id"], norm, max(errs), len(errs), time.perf_counter() - t


def summarize(res, key, rows):
    worst = max(r[2] for r in rows)
    norm = max(abs(r[1] - 1) for r in rows)
    bad = [r[0] for r in rows if not r[2] < TOL]
    return res.part(key, FAIL if bad or norm > NORM_TOL else PASS, states=len(rows), cuts_per_state=rows[0][3],
                    max_frobenius_error=worst, max_norm_deviation=norm, failed=bad,
                    ids=[r[0] for r in rows] if len(rows) <= 10 else f'{len(rows)} records',
                    seconds_per_state=round(float(np.mean([r[4] for r in rows])), 2),
                    summary=f'{len(rows)} states x {rows[0][3]} cuts, worst error {worst:.2e}')


def main():
    args = parse_args(__doc__)
    single_thread_env()
    res = Result('dense_ame', args)
    r7 = load_records(7)
    with pool(args.workers) as p:
        rows = p.map(_one, r7, chunksize=5)
    summarize(res, 'N7 records', rows)
    summarize(res, 'Shi et al. AME(7,6) (rebuilt from formula)', [_one(dict(id='shi', N=7, psi=shi_state()))])
    r9 = load_records(9)
    if args.full:
        sample = r9
    else:
        ids = sorted(random.Random(SAMPLE_SEED).sample([r['id'] for r in r9], SAMPLE_SIZE))
        sample = [r for r in r9 if r['id'] in ids]
    ncuts = None if args.full else FAST_CUTS
    with pool(min(args.workers, 3)) as p:
        rows = p.starmap(_one, [(r, ncuts) for r in sample], chunksize=1)
    summarize(res, 'N9 records' + ('' if args.full else f' (seeded sample, {FAST_CUTS} of 126 cuts each)'), rows)
    res.data['N9_sample'] = dict(seed=SAMPLE_SEED, size=len(sample), ids=[r['id'] for r in sample],
                                 cuts={r['id']: [list(c) for c in sample_cuts(9, r['id'], ncuts)] for r in sample})
    if args.full:
        try:
            summarize(res, 'Kitamura AME(9,6)', [_one(kitamura_record())])
        except ReferenceMissing as e:
            res.part('Kitamura AME(9,6)', NOT_RUN, summary=str(e))
    return res.finish()


if __name__ == '__main__':
    raise SystemExit(main())
