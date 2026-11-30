"""Exact certificates for the three Ising-edge families psi(t) = exp(i t Z_i Z_j) psi_0.

For each family in data/families.json:
  - tangent: the Ising column is an exact kernel vector, and the kernel is
    exactly the 20 trivial directions plus this one;
  - all real t: every allowed cut correlation vanishes identically in t
    (exact Laurent-coefficient check), so psi(t) is AME for every real t;
  - LU: the exact Laurent polynomial of the mean J over all 315 partitions is
    non-constant, so the family meets a continuum of LU classes (also modulo
    party permutations); each partition's polynomial is checked exactly
    against an independent quadratic-phase evaluation at t = pi/12;
  - with Kitamura's state present: a rigorous lower bound of mean J(t) over
    all t exceeds Kitamura's mean J, or an upper bound is below it (else the
    comparison is reported as inconclusive, not as a failure).
"""
from __future__ import annotations

import itertools
from fractions import Fraction

from .. import families as fam
from ..invariants import fingerprint
from ..records import by_id, load_families, load_records
from ..reference import ReferenceMissing, kitamura_record
from .common import FAIL, NOT_RUN, PASS, Result, parse_args, pool, single_thread_env


def _one(job):
    f, rec = job
    cert = fam.certify(rec, f['pair'])
    poly = fam.mean_polynomial(rec, f['pair'])
    features = poly.pop('features')
    # store the partition with the largest variation for the dense check
    best = max(features, key=lambda ft: sum(abs(Fraction(v['real'])) + abs(Fraction(v['imag_sqrt3']))
                                            for e, v in ft['coefficients'].items() if e != '0'))
    poly['selected_partition'] = best
    poly['global_mean_lower_bound'] = str(fam.mean_lower_bound(poly['mean']))
    coeffs = {int(e): (Fraction(v['real']), Fraction(v['imag_sqrt3'])) for e, v in poly['mean'].items()}
    poly['global_mean_upper_bound'] = str(2 * coeffs[0][0] - fam.mean_lower_bound(poly['mean']))
    return f['id'], cert, poly


_FP = {}


def _fingerprint(rec):
    if rec['id'] not in _FP:
        _FP[rec['id']] = fingerprint(rec)
    return _FP[rec['id']]


def label_consistent_permutations(ra, pa, rb, pb):
    """Party permutations P (coupled->coupled, pair->pair) with J_b(P(part)) = J_a(part) for all
    315 labelled partitions.  Equal labelled invariants do not prove LU equivalence."""
    la = {(v['A'], tuple(v['B'])): v['J'] for v in _fingerprint(ra)['values']}
    lb = {(v['A'], tuple(v['B'])): v['J'] for v in _fingerprint(rb)['values']}
    Sa, Sb = sorted(ra['S']), sorted(rb['S'])
    Fa = [i for i in range(9) if i not in Sa]
    Fb = [i for i in range(9) if i not in Sb]
    hits = []
    for pp in itertools.permutations(Sb):
        perm_s = dict(zip(Sa, pp))
        if {perm_s[pa[0]], perm_s[pa[1]]} != set(pb):
            continue
        for pf in itertools.permutations(Fb):
            perm = {**perm_s, **dict(zip(Fa, pf))}
            for (A, B), J in la.items():
                E = [i for i in range(9) if i != A and i not in B]
                key = (perm[A], min(tuple(sorted(perm[i] for i in B)), tuple(sorted(perm[i] for i in E))))
                if lb[key] != J:
                    break
            else:
                hits.append([perm[i] for i in range(9)])
    return hits


def main():
    args = parse_args(__doc__)
    single_thread_env()
    res = Result('families', args)
    recs = by_id(load_records(9))
    fams = load_families()
    with pool(min(args.workers, 3)) as p:
        rows = p.map(_one, [(f, recs[f['base']]) for f in fams], chunksize=1)
    out = {}
    try:
        kit_mean = Fraction(fingerprint(kitamura_record())['mean_J'])
    except ReferenceMissing as e:
        kit_mean, missing = None, str(e)
    for f, (fid, cert, poly) in zip(fams, rows):
        out[fid] = dict(family=f, certificate=cert, invariant=poly)
        label = f"{fid} {f['base']} pair {tuple(f['pair'])}"
        res.part(f'{label}: tangent kernel', PASS if cert['tangent_certified'] else FAIL,
                 summary=f"gram rank {cert['gram_rank_lower_bound']}/{cert['real_variables']}, "
                         f"kernel {cert['exact_kernel_dimension']} = {cert['trivial_rank']} trivial + 1")
        res.part(f'{label}: AME for all real t', PASS if cert['all_real_t_certified'] else FAIL,
                 summary=f"{cert['cut_correlations_checked']} correlations, {cert['laurent_groups_checked']} "
                         f"Laurent groups, {cert['laurent_group_failures']} failures")
        ok = poly['mean_nonconstant'] and poly['root_check_failures'] == 0
        res.part(f'{label}: mean J(t) non-constant (continuum of LU classes)', PASS if ok else FAIL,
                 summary=f"mean J(0) = {poly['mean_at_0']}, d/dt at 0 = sqrt(3) * "
                         f"{poly['mean_derivative_at_0_over_sqrt3']}, root checks "
                         f"{poly['root_check_features'] - poly['root_check_failures']}/{poly['root_check_features']}")
        if kit_mean is None:
            res.part(f'{label}: every point inequivalent to Kitamura', NOT_RUN, summary=missing)
        else:
            lo, hi = Fraction(poly['global_mean_lower_bound']), Fraction(poly['global_mean_upper_bound'])
            sep = lo > kit_mean or hi < kit_mean
            res.part(f'{label}: every point inequivalent to Kitamura', PASS if sep else NOT_RUN,
                     kitamura_mean_J=str(kit_mean), bounds=[str(lo), str(hi)],
                     summary=f'mean J(t) in [{float(lo):.6f}, {float(hi):.6f}] for all t; Kitamura '
                             f'{float(kit_mean):.6f}' + ('' if sep else ' (bounds inconclusive)'))
    # Informational: can the exact invariants tell the families apart?
    for (fa, (ia, _, pa)), (fb, (ib, _, pb)) in itertools.combinations(zip(fams, rows), 2):
        same_poly = pa['mean'] == pb['mean']
        ra, rb = recs[fa['base']], recs[fb['base']]
        same_hist = _fingerprint(ra)['histogram_sha256'] == _fingerprint(rb)['histogram_sha256']
        perms = label_consistent_permutations(ra, fa['pair'], rb, fb['pair']) if same_poly and same_hist else []
        out.setdefault('comparisons', []).append(dict(pair=[ia, ib], same_mean_polynomial=same_poly,
                                                      same_J_histogram_at_t0=same_hist,
                                                      label_consistent_permutations=perms))
        res.part(f'{ia} vs {ib}: exact J comparison (informational)', PASS,
                 same_mean_polynomial=same_poly, same_J_histogram_at_t0=same_hist,
                 label_consistent_permutations=perms,
                 summary='mean J(t) polynomials differ (the parametrised families differ; whether '
                         'individual points are LU-related is not decided)' if not same_poly else
                 f'NOT separated: identical mean J(t) polynomial and t=0 histogram; {len(perms)} party '
                 f'permutation(s) match all 315 labelled J values {perms}; LU equivalence unresolved')
    res.data['families'] = out
    return res.finish()


if __name__ == '__main__':
    raise SystemExit(main())
