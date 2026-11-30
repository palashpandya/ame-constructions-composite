"""Exact tangent screen (fixed C, B; arbitrary complex binary amplitudes).

For every N=9 record: certified nullity of the integer Jacobian of the AME cut
equations, compared with the 20 explicit local-unitary directions; any excess
is tested against the 36 Ising phases (-1)^(x_i + x_j).
Claims: the excess is exactly 0 for all records except the three family bases
in data/families.json, which have excess exactly 1, explained by their pair.
With Kitamura's state present it must be rigid (excess 0), else NOT RUN.
"""
from __future__ import annotations

import time

from ..records import load_families, load_records
from ..reference import ReferenceMissing, kitamura_record
from ..tangent import build_jacobian, modular_rank, modular_rank_blocked, screen
from .common import FAIL, NOT_RUN, PASS, Result, parse_args, pool, single_thread_env


def _one(rec):
    t = time.perf_counter()
    out = screen(rec)
    out['seconds'] = round(time.perf_counter() - t, 2)
    return rec['id'], out


def _rank_crosscheck(rec):
    J, _ = build_jacobian(rec)
    g = (J.T @ J).toarray()
    return rec['id'], modular_rank(g, 1009), modular_rank_blocked(g, 1009)


def main():
    args = parse_args(__doc__)
    single_thread_env()
    res = Result('tangent_screen', args)
    recs = load_records(9)
    expected = {f['base']: f['pair'] for f in load_families()}
    with pool(args.workers) as p:
        rows = dict(p.map(_one, recs, chunksize=2))
    res.data['screen'] = rows
    unresolved = [k for k, o in rows.items() if o['excess_exact'] is None]
    flexible = {k: o['ising_pairs'] for k, o in rows.items() if o['excess_exact']}
    hist = {}
    for o in rows.values():
        hist[o['excess_exact']] = hist.get(o['excess_exact'], 0) + 1
    ok = (not unresolved and set(flexible) == set(expected) and
          all(rows[k]['excess_exact'] == 1 and flexible[k] == [expected[k]] for k in expected))
    res.part('N9 free-direction screen', PASS if ok else FAIL, records=len(rows),
             excess_histogram={str(k): v for k, v in hist.items()}, flexible=flexible, unresolved=unresolved,
             summary=f"{hist.get(0, 0)} rigid (excess 0), {len(flexible)} with excess 1 "
                     f"{sorted(flexible.items())}, {len(unresolved)} unresolved")
    picks = [r for r in recs if r['id'] in ('N9_s0507_i000', 'N9_s0507_i009')]
    with pool(min(args.workers, 2)) as p:
        cross = p.map(_rank_crosscheck, picks)
    res.part('blocked modular rank equals unblocked rank', PASS if all(a == b for _, a, b in cross) else FAIL,
             rows=cross, summary=', '.join(f'{i}: {a} = {b}' for i, a, b in cross))
    try:
        kit = kitamura_record()
        _, o = _one(kit)
        res.part('Kitamura rigid in the fixed-C,B ansatz', PASS if o['excess_exact'] == 0 else FAIL, screen=o,
                 summary=f"rank {o['rank_lower_bound']}, trivial {o['trivial_rank']}, excess {o['excess_exact']}")
    except ReferenceMissing as e:
        res.part('Kitamura rigid in the fixed-C,B ansatz', NOT_RUN, summary=str(e))
    return res.finish()


if __name__ == '__main__':
    raise SystemExit(main())
