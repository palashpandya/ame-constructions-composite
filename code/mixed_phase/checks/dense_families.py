"""Dense checks of the Ising-edge families at finite t (independent of the
exact certificates): full AME on all 126 balanced cuts, and dense J on the
partition with the largest Laurent variation, compared with the exact Laurent
polynomial (from results/families.json, recomputed if absent).

fast: t = 0.37 for AME on a seeded sample of 42 of the 126 cuts per family
      (dense_ame.sample_cuts, label "<base id>-t0.37"); J at t = 0 and 0.37.
full: t in {pi/16, 0.37, 1.0} for AME on all 126 cuts, J at those t and 0, plus a
      random local U(6) control.
"""
from __future__ import annotations

import json
from fractions import Fraction

import numpy as np

from .. import families as fam
from .._paths import RESULTS
from ..dense import all_cut_errors, random_local_unitaries, realignment_J
from ..records import apply_ising_phase, build_state, by_id, load_families, load_records
from .common import FAIL, PASS, Result, parse_args, pool, single_thread_env
from .dense_ame import sample_cuts

TOL = 1e-12


def _ame(job):
    rec, pair, t, ncuts = job
    psi = apply_ising_phase(build_state(rec), 9, *pair, t)
    errs = all_cut_errors(psi, 9, sample_cuts(9, f"{rec['id']}-t{t:.2f}", ncuts))
    return max(errs), float(np.sqrt(np.sum(np.abs(psi) ** 2, dtype=np.float64)))


def _J(job):
    rec, pair, t, part, lu = job
    psi = apply_ising_phase(build_state(rec), 9, *pair, t)
    if lu is not None:
        psi = random_local_unitaries(psi, 9, np.random.default_rng(lu))
    return realignment_J(psi, 9, *part)


def selected_partitions(fams, recs):
    path = RESULTS / 'families.json'
    stored = json.loads(path.read_text())['families'] if path.exists() else {}
    out = {}
    for f in fams:
        sel = stored.get(f['id'], {}).get('invariant', {}).get('selected_partition')
        if sel is None:     # recompute the Laurent polynomials (about a minute per family)
            poly = fam.mean_polynomial(recs[f['base']], f['pair'], root_check=False)['features']
            sel = max(poly, key=lambda ft: sum(abs(Fraction(v['real'])) + abs(Fraction(v['imag_sqrt3']))
                                               for e, v in ft['coefficients'].items() if e != '0'))
        out[f['id']] = sel
    return out


def main():
    args = parse_args(__doc__)
    single_thread_env()
    res = Result('dense_families', args)
    recs = by_id(load_records(9))
    fams = load_families()
    sel = selected_partitions(fams, recs)
    ts_ame = [np.pi / 16, 0.37, 1.0] if args.full else [0.37]
    ts_J = [0.0, np.pi / 16, 0.37, 1.0] if args.full else [0.0, 0.37]
    ncuts = None if args.full else 42
    ame_jobs = [(recs[f['base']], f['pair'], t, ncuts) for f in fams for t in ts_ame]
    J_jobs = []
    for f in fams:
        s = sel[f['id']]
        part = (s['A'], tuple(s['B']), tuple(s['E']))
        J_jobs += [(recs[f['base']], f['pair'], t, part, None) for t in ts_J]
        if args.full:
            J_jobs.append((recs[f['base']], f['pair'], 0.37, part, 4242))
    with pool(min(args.workers, 3)) as p:
        ame = p.map(_ame, ame_jobs, chunksize=1)
        Js = p.map(_J, J_jobs, chunksize=1)
    rows = {}
    for (rec, pair, t, nc), (err, norm) in zip(ame_jobs, ame):
        rows.setdefault(rec['id'], {})[f'ame_t={t:.6f}'] = dict(max_frobenius_error=err, norm=norm,
                                                              cuts=126 if nc is None else nc)
    for f in fams:
        rid = f['base']
        mine = [(job, J) for job, J in zip(J_jobs, Js) if job[0]['id'] == rid]
        coeffs = {int(e): (Fraction(v['real']), Fraction(v['imag_sqrt3']))
                  for e, v in sel[f['id']]['coefficients'].items()}
        js = []
        for (rec, pair, t, part, lu), J in mine:
            js.append(dict(t=t, partition=[part[0], list(part[1]), list(part[2])], random_LU_seed=lu,
                           dense_J=J, laurent_J=fam.value(coeffs, t)))
        rows[rid]['J'] = js
        errs = [v['max_frobenius_error'] for k, v in rows[rid].items() if k.startswith('ame')]
        jerr = max(abs(j['dense_J'] - j['laurent_J']) for j in js)
        plain = [j['dense_J'] for j in js if j['random_LU_seed'] is None]
        moves = max(plain) - min(plain)
        ok = max(errs) < TOL and jerr < TOL and moves > 1e-4
        res.part(f"{f['id']} {rid} pair {tuple(f['pair'])}", PASS if ok else FAIL, **rows[rid],
                 summary=f'AME at t={["%.3f" % t for t in ts_ame]} ({126 if args.full else 42} cuts): worst {max(errs):.1e}; dense J vs Laurent '
                         f'{jerr:.1e}; J moves by {moves:.4f}')
    return res.finish()


if __name__ == '__main__':
    raise SystemExit(main())
