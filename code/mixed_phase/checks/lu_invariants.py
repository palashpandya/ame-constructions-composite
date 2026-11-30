"""Exact local-unitary invariants J (realignment purity) and dense controls.

Claims checked
  LU1: the 19 seed-507 AME(9,6) records have pairwise different exact mean J
       over the 315 unordered 1|4|4 partitions, so they are 19 LU classes even
       allowing party permutations (and complex conjugation); values match the
       published LU1 table.  With Kitamura's state present: its mean J is
       153/1792 and differs from all 19 (else NOT RUN).
  LU76: the 100 N=7 records, with exact mean J and the exact 70-value
       histogram, against Shi et al.'s AME(7,6) (dense, float): Shi's mean J is
       smaller than every blind value; blind records form at least 99 classes;
       the only unresolved pair is reported.
  Controls: exact vs dense J on sampled partitions; dense J invariance under
       random local U(6) on all parties; B <-> E symmetry for Shi.
full: also exact fingerprints of all 213 N=9 records (classes are reported).
"""
from __future__ import annotations

import itertools
import random
from fractions import Fraction

import numpy as np

from ..dense import random_local_unitaries, realignment_J
from ..invariants import J_exact, fingerprint, partitions
from ..records import build_state, by_id, load_records
from ..reference import ReferenceMissing, kitamura_record, shi_state
from .common import FAIL, NOT_RUN, PASS, Result, parse_args, pool, single_thread_env

# Reference table of the original invariant computation:
# id: (J for 0 | 1234 | 5678, exact mean J over 315 partitions, distinct values)
LU1_TABLE = {
    'kitamura': ('7/64', '153/1792', 74),
    'N9_s0507_i000': ('61/1024', '172987/1935360', 77),
    'N9_s0507_i001': ('333/4096', '11551/129024', 75),
    'N9_s0507_i002': ('21/256', '174133/1935360', 74),
    'N9_s0507_i003': ('3/32', '8663/96768', 87),
    'N9_s0507_i004': ('11/96', '117599/1290240', 63),
    'N9_s0507_i005': ('65/1024', '190933/1935360', 56),
    'N9_s0507_i006': ('21/256', '43817/483840', 61),
    'N9_s0507_i007': ('65/1024', '171587/1935360', 74),
    'N9_s0507_i008': ('37/512', '2301/28672', 75),
    'N9_s0507_i009': ('43/512', '27907/322560', 94),
    'N9_s0507_i010': ('21/256', '12767/143360', 73),
    'N9_s0507_i012': ('229/3072', '172309/1935360', 73),
    'N9_s0507_i013': ('11/128', '83843/967680', 86),
    'N9_s0507_i014': ('3/32', '24979/276480', 73),
    'N9_s0507_i015': ('9/128', '54461/645120', 84),
    'N9_s0507_i016': ('1/8', '339497/3870720', 89),
    'N9_s0507_i017': ('133/2048', '179471/1935360', 69),
    'N9_s0507_i018': ('63/1024', '5261/60480', 86),
    'N9_s0507_i019': ('19/256', '120781/1290240', 68),
}
TOL = 1e-12


def _fp(rec):
    fp = fingerprint(rec)
    fixed = next(v['J'] for v in fp['values'] if v['A'] == 0 and v['B'] == [1, 2, 3, 4])
    return rec['id'], dict(fixed_J=fixed, **{k: fp[k] for k in ('mean_J', 'distinct_values', 'histogram',
                                                                  'histogram_sha256', 'partitions')})


def _dense_pair(job):
    """(record, a, B, E, random-LU seed or None, tag) -> row with exact and dense J."""
    rec, a, B, E, lu, tag = job
    psi = build_state(rec)
    if lu is not None:
        psi = random_local_unitaries(psi, len(rec['G']), np.random.default_rng(lu))
    return dict(tag=tag, id=rec['id'], partition=[a, list(B), list(E)], random_LU_seed=lu,
                exact=float(J_exact(rec, a, min(tuple(B), tuple(E)))),
                dense=realignment_J(psi, len(rec['G']), a, B, E))


def classes(values):
    groups = {}
    for k, v in values.items():
        groups.setdefault(v, []).append(k)
    return groups


def lu_N9(res, args):
    recs = load_records(9)
    targets = recs if args.full else [r for r in recs if r['seed'] == 507]
    try:
        kit = kitamura_record()
        targets = targets + [kit]
    except ReferenceMissing as e:
        kit, missing = None, str(e)
    with pool(args.workers) as p:
        fps = dict(p.map(_fp, targets, chunksize=1))
    res.data['N9_fingerprints'] = {k: {kk: vv for kk, vv in v.items() if kk != 'histogram'} for k, v in fps.items()}
    blind = {k: Fraction(v['mean_J']) for k, v in fps.items() if k.startswith('N9_s0507')}
    groups = classes(blind)
    mism = [k for k in blind if (fps[k]['fixed_J'], fps[k]['mean_J'], fps[k]['distinct_values']) !=
            (LU1_TABLE[k][0], LU1_TABLE[k][1], LU1_TABLE[k][2])]
    vals = sorted(blind.values())
    gap = min(b - a for a, b in zip(vals, vals[1:]))
    res.part('LU1 19 seed-507 states pairwise LU-inequivalent', PASS if len(groups) == 19 == len(blind) else FAIL,
             distinct_means=len(groups), smallest_gap=str(gap),
             summary=f'{len(groups)} distinct exact mean J among {len(blind)} states; smallest gap {gap}')
    res.part('LU1 values match published table', FAIL if mism else PASS, mismatched=mism,
             summary='fixed J, mean J and distinct-value counts equal LU1 REPORT.md for all 19')
    if kit is None:
        res.part('LU1 Kitamura inequivalent to all 19', NOT_RUN, summary=missing)
    else:
        km = Fraction(fps['kitamura']['mean_J'])
        sep = min(abs(km - v) for v in blind.values())
        ok = km == Fraction(LU1_TABLE['kitamura'][1]) and sep > 0
        res.part('LU1 Kitamura inequivalent to all 19', PASS if ok else FAIL, kitamura_mean_J=str(km),
                 smallest_separation=str(sep), summary=f'Kitamura mean J {km}; smallest separation {sep}')
    if args.full:
        allm = {k: Fraction(v['mean_J']) for k, v in fps.items() if k != 'kitamura'}
        hist = {k: v['histogram_sha256'] for k, v in fps.items() if k != 'kitamura'}
        g = classes(allm)
        gh = classes({k: (allm[k], hist[k]) for k in allm})
        ties = [v for v in gh.values() if len(v) > 1]
        res.part('all N9 records: exact LU classes (informational)', PASS, records=len(allm),
                 classes_by_mean=len(g), classes_by_mean_and_histogram=len(gh), unresolved_groups=ties,
                 summary=f'{len(allm)} records -> at least {len(gh)} LU classes (mean J + histogram)')
    # Dense controls: exact vs dense; random local U(6) invariance.
    rid = by_id(recs)
    rng = random.Random(20261109)
    parts = list(partitions(9))
    jobs = []
    for i in ('N9_s0507_i000', 'N9_s0507_i018'):
        for a, B, E in [parts[0], rng.choice(parts[1:])]:
            jobs.append((rid[i], a, B, E, None, 'exact_vs_dense'))
    a, B, E = rng.choice(parts)
    jobs.append((rid['N9_s0507_i005'], a, B, E, 901, 'random_U6'))
    jobs.append((rid['N9_s0507_i005'], a, E, B, None, 'B_E_exchange'))
    if kit is not None:
        jobs.append((kit, *parts[0], None, 'exact_vs_dense'))
    with pool(min(args.workers, 3)) as p:
        rows = p.map(_dense_pair, jobs, chunksize=1)
    worst = {t: max([abs(r['exact'] - r['dense']) for r in rows if r['tag'] == t] or [0.0])
             for t in ('exact_vs_dense', 'random_U6', 'B_E_exchange')}
    ok = all(v < TOL for v in worst.values())
    res.part('N9 dense controls', PASS if ok else FAIL, rows=rows, max_error_by_control=worst,
             summary=f"{len(rows)} dense J: exact-vs-dense {worst['exact_vs_dense']:.1e}, "
                     f"random U(6) {worst['random_U6']:.1e}, B<->E {worst['B_E_exchange']:.1e}")


def _fp7(rec):
    fp = fingerprint(rec)
    return rec['id'], fp['mean_J'], tuple(sorted(Fraction(v['J']) for v in fp['values']))


def lu_N7(res, args):
    recs = load_records(7)
    with pool(args.workers) as p:
        rows = p.map(_fp7, recs, chunksize=5)
    mean = {k: Fraction(m) for k, m, _ in rows}
    hist = {k: h for k, _, h in rows}
    # Shi et al.: dense, all 140 ordered partitions (B <-> E symmetry checked, not assumed).
    shi = shi_state()
    ordered = [(a, B, tuple(i for i in range(7) if i != a and i not in B))
               for a in range(7) for B in itertools.combinations([i for i in range(7) if i != a], 3)]
    vals = {p_: realignment_J(shi, 7, *p_) for p_ in ordered}
    sym = max(abs(vals[(a, B, E)] - vals[(a, E, B)]) for a, B, E in ordered)
    shi_mean = float(np.mean(list(vals.values())))
    scrambled = random_local_unitaries(shi, 7, np.random.default_rng(7))
    lu_err = max(abs(realignment_J(scrambled, 7, *p_) - vals[p_]) for p_ in ordered[:20])
    # exact vs dense on a few blind N=7 partitions
    rng = random.Random(7)
    cmp = []
    for r in rng.sample(recs, 3):
        psi = build_state(r)
        for a, B, E in rng.sample(list(partitions(7)), 3):
            cmp.append(abs(float(J_exact(r, a, B)) - realignment_J(psi, 7, a, B, E)))
    blind_min = min(mean.values())
    gm = classes(mean)
    gh = classes({k: (mean[k], hist[k]) for k in mean})
    ties = sorted(v for v in gh.values() if len(v) > 1)
    ok_controls = sym < TOL and lu_err < TOL and max(cmp) < TOL
    res.part('N7 controls', PASS if ok_controls else FAIL, shi_B_E_symmetry=sym, shi_random_U6_error=lu_err,
             exact_vs_dense_max=max(cmp),
             summary=f'B<->E {sym:.1e}, random U(6) {lu_err:.1e}, exact-vs-dense {max(cmp):.1e}')
    gap = float(blind_min) - shi_mean
    res.part('LU76 Shi AME(7,6) inequivalent to all 100 N=7 records', PASS if gap > 1e-6 else FAIL,
             shi_mean_J=shi_mean, shi_mean_J_fraction_fit=str(Fraction(shi_mean).limit_denominator(10 ** 6)),
             smallest_blind_mean_J=str(blind_min), gap=gap,
             summary=f'Shi mean J {shi_mean:.6f} < smallest blind mean {float(blind_min):.6f} (gap {gap:.2e})')
    hist_gap = min(max(abs(x - y) for x, y in zip(hist[a], hist[b]))
                   for a, b in itertools.combinations(mean, 2) if hist[a] != hist[b])
    res.part('LU76 classes among the 100 N=7 records', PASS if len(gh) >= 99 else FAIL,
             classes_by_mean=len(gm), classes_by_mean_and_histogram=len(gh), unresolved=ties,
             smallest_histogram_separation=str(hist_gap),
             summary=f'{len(gm)} distinct exact means; {len(gh)} classes with histograms; unresolved {ties}')
    res.data['N7_mean_J'] = {k: str(v) for k, v in mean.items()}


def main():
    args = parse_args(__doc__)
    single_thread_env()
    res = Result('lu_invariants', args)
    lu_N9(res, args)
    lu_N7(res, args)
    return res.finish()


if __name__ == '__main__':
    raise SystemExit(main())
