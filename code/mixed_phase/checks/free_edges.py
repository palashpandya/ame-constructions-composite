"""LU3: the free-edge rule and the higher-dimensional families.

Claims checked (all fast; --full adds more Shi tangent points and finer step controls)
  rule N=9   the unique-canceller rule flags exactly the 3 family bases with their
             pairs among the 213 N=9 records; each flagged edge raises the rank of the
             complete local tangent (dimension 20 on every record) by exactly 1.
  corners    corner control: for all 213 x 36 edges, toggling G_ij alone keeps the exact
             PhaseGate score 0 iff the rule admits the edge.
  N=7 screen exact full-alpha kernels of all 100 N=7 records (two primes; integer basis
             = local + Walsh phase/amplitude + stored extra columns), the essential
             histogram, edge statistics, joint cubes, the blind7_005 higher-Z and
             amplitude counterexample and the blind7_002 non-joint corner example.
  steered    the steering constructor regenerates the two-parameter N=7 state bit for
             bit; all 4 corners pass; local rank 18 -> 20; dense AME at 5 angle points,
             two nonzero singular values of a 70-feature J Jacobian, random U(6) control.
  Shi        exact: no off-diagonal term survives for any of the 16 branch phases;
             weights fixed; branch-phase torus has 8 essential directions over the
             model's local phases; numerical: rank of the full local-U(6) tangent
             246 -> 254 with the 16 phase tangents (8 essential); dense AME at three
             eight-angle points with varying J.
"""
from __future__ import annotations

import itertools
import json
from collections import Counter

import numpy as np

from .. import free_edges as fe
from ..algebra import digits
from ..dense import all_cut_errors, random_local_unitaries, realignment_J
from ..invariants import partitions
from ..records import build_state, by_id, load_families, load_records
from ..steering import steer
from ..tangent import build_jacobian, ising_direction, modular_rank, modular_rank_blocked
from .._paths import DATA
from .common import FAIL, PASS, Result, parse_args, pool, single_thread_env

PRIMES = (1009, 10007)
TOL = 1e-12
# Expected values from the original N=7 screen
N7_EXPECTED = dict(
    essential_histogram={2: 1, 3: 10, 4: 12, 5: 9, 6: 13, 7: 12, 8: 9, 9: 11, 10: 5, 11: 5, 12: 4, 13: 6, 14: 2, 20: 1},
    with_edges=65, edge_rank_histogram={0: 35, 1: 26, 2: 22, 3: 12, 4: 5}, without_edges_higher_phase=34,
    with_mixed_extra=23, joint_cubes=21, lu_dims={18: 98, 20: 2})


def mrank(a):
    return max(modular_rank(a, p) for p in PRIMES)


# ------------------------------------------------------------------ N = 9
def _n9(rec):
    edges, forbidden = fe.free_edges(rec)
    T, _, gauge = fe.lu_columns(rec)
    base = mrank(T)
    if edges:
        app = np.c_[T, *[ising_direction(9, i, j)[:, None] for i, j in edges]]
        excess = mrank(app) - base
    else:
        excess = 0
    singles = fe.toggle_scores(rec, [])  # unchanged graph
    corner_bad = []
    allowed = set(edges)
    for e in itertools.combinations(range(9), 2):
        s = fe.toggle_scores(rec, [e])[1]
        if (s == 0) != (e in allowed):
            corner_bad.append(e)
    return rec['id'], dict(edges=[list(e) for e in edges], local_rank=base, essential_edges=excess,
                           forbidden=len(forbidden), corner_disagreements=corner_bad, base_score=singles[0])


# ------------------------------------------------------------------ N = 7
def _n7(job):
    rec, extra = job
    N, m = 7, 128
    J, _ = build_jacobian(rec)
    T, _, gauge = fe.lu_columns(rec)
    assert not (J @ T).any()
    gram = (J.T @ J).toarray()
    gr = {p: modular_rank_blocked(gram, p) for p in PRIMES}
    W = fe.walsh(N)
    rf = np.flatnonzero(~np.any(J[:, :m] @ W.T != 0, axis=0))     # pure amplitude Walsh kernel columns
    sf = np.flatnonzero(~np.any(J[:, m:] @ W.T != 0, axis=0))     # pure phase Walsh kernel columns
    cols = [T, np.r_[W[rf].T, np.zeros((m, len(rf)), np.int64)], np.r_[np.zeros((m, len(sf)), np.int64), W[sf].T]]
    if extra:
        cols.append(np.array(extra, np.int64).T)
    basis = np.concatenate(cols, axis=1)
    residual_zero = not (J @ basis).any()
    br = {p: modular_rank(basis, p) for p in PRIMES}
    exact = residual_zero and max(gr.values()) + min(br.values()) == 2 * m and len(set(br.values())) == 1
    tr = mrank(T)
    edges, _ = fe.free_edges(rec)
    zfree = set(sf.tolist())
    edges_ok = all(((1 << (N - 1 - i)) | (1 << (N - 1 - j))) in zfree for i, j in edges)
    er = mrank(np.c_[T, *[ising_direction(N, i, j)[:, None] for i, j in edges]]) - tr if edges else 0
    zr = mrank(np.c_[T, np.r_[np.zeros((m, len(sf)), np.int64), W[sf].T]]) - tr
    cubes = 0
    for size in range(2, len(edges) + 1):
        for sel in itertools.combinations(edges, size):
            if max(fe.toggle_scores(rec, list(sel))) == 0:
                cubes += 1
    return rec['id'], dict(gram_ranks={str(p): v for p, v in gr.items()}, basis_ranks={str(p): v for p, v in br.items()},
                           exact=exact, kernel=min(br.values()), local=tr, essential=min(br.values()) - tr,
                           free_edges=[list(e) for e in edges], edges_in_phase_kernel=edges_ok,
                           edge_essential_rank=er, all_Z_essential_rank=zr, mixed_extra=len(extra), joint_cubes=cubes)


def zsign(N, sites):
    """(-1)^{sum_{i in sites} x_i} on the full 6^N index (z = 3x + y)."""
    idx = np.arange(6 ** N)
    s = np.ones(len(idx), np.int8)
    for i in sites:
        s *= (1 - 2 * ((idx // 6 ** (N - 1 - i)) % 6 // 3)).astype(np.int8)
    return s


def dense_family(base, gens, kind, points, rng_seed, jac_point=None, N=7):
    zs = [zsign(N, g) for g in gens]

    def at(v):
        if kind == 'amplitude':
            return base * (np.cos(v[0]) + np.sin(v[0]) * zs[0])
        return base * np.exp(1j * sum(t * z for t, z in zip(v, zs)))
    states = [at(np.array(v, float)) for v in points]
    errs = [max(all_cut_errors(s, N)) for s in states]
    norms = [abs(float(np.sqrt(np.sum(abs(s) ** 2))) - 1) for s in states]
    parts = list(partitions(N))
    f0 = np.array([realignment_J(states[0], N, *p) for p in parts])
    f1 = np.array([realignment_J(states[-1], N, *p) for p in parts])
    k = int(np.argmax(abs(f0 - f1)))
    vals = [realignment_J(s, N, *parts[k]) for s in states]
    ctrl = abs(realignment_J(random_local_unitaries(states[-1], N, np.random.default_rng(rng_seed)), N, *parts[k]) - vals[-1])
    out = dict(points=[list(map(float, p)) for p in points], max_ame_error=max(errs), max_norm_error=max(norms),
               partition=[parts[k][0], list(parts[k][1]), list(parts[k][2])], J_values=vals,
               J_range=max(vals) - min(vals), random_U6_error=ctrl)
    if jac_point is not None:
        eps = 1e-4
        D = []
        for j in range(len(gens)):
            e = eps * np.eye(len(gens))[j]
            p_, m_ = at(np.array(jac_point) + e), at(np.array(jac_point) - e)
            D.append([(realignment_J(p_, N, *p) - realignment_J(m_, N, *p)) / (2 * eps) for p in parts])
        out['invariant_jacobian_singular_values'] = np.linalg.svd(np.array(D).T, compute_uv=False).tolist()
    return out


def main():
    args = parse_args(__doc__)
    single_thread_env()
    res = Result('free_edges', args)

    # ---- N = 9 rule and corner control
    r9 = load_records(9)
    with pool(args.workers) as p:
        rows = dict(p.map(_n9, r9, chunksize=4))
    expected = {f['base']: [f['pair']] for f in load_families()}
    flagged = {k: v['edges'] for k, v in rows.items() if v['edges']}
    ok = (flagged == expected and all(rows[k]['essential_edges'] == 1 for k in expected)
          and {v['local_rank'] for v in rows.values()} == {20})
    res.part('rule N=9: flags exactly the 3 family bases', PASS if ok else FAIL, flagged=flagged,
             local_ranks=sorted({v['local_rank'] for v in rows.values()}),
             summary=f'{len(flagged)} flagged of {len(rows)}: {sorted(flagged.items())}; each essential (+1 over local rank 20)')
    bad = {k: v['corner_disagreements'] for k, v in rows.items() if v['corner_disagreements'] or v['base_score']}
    res.part('corner control N=9: single graph toggles agree with the rule', FAIL if bad else PASS,
             edge_tests=36 * len(rows), disagreements=bad, summary=f'{36 * len(rows)} toggles, {len(bad)} disagreements')

    # ---- N = 7 screen
    extras = json.loads((DATA / 'lu3_n7_extra_kernel_columns.json').read_text())['columns']
    r7 = load_records(7)
    with pool(args.workers) as p:
        s7 = dict(p.map(_n7, [(r, extras.get(r['id'], [])) for r in r7], chunksize=4))
    res.data['N7_screen'] = s7
    got = dict(
        essential_histogram=dict(sorted(Counter(v['essential'] for v in s7.values()).items())),
        with_edges=sum(bool(v['free_edges']) for v in s7.values()),
        edge_rank_histogram=dict(sorted(Counter(v['edge_essential_rank'] for v in s7.values()).items())),
        without_edges_higher_phase=sum(not v['free_edges'] and v['all_Z_essential_rank'] > 0 for v in s7.values()),
        with_mixed_extra=sum(v['mixed_extra'] > 0 for v in s7.values()),
        joint_cubes=sum(v['joint_cubes'] > 0 for v in s7.values()),
        lu_dims=dict(sorted(Counter(v['local'] for v in s7.values()).items())))
    exp = {k: (dict(sorted(v.items())) if isinstance(v, dict) else v) for k, v in N7_EXPECTED.items()}
    exact_all = all(v['exact'] and v['edges_in_phase_kernel'] for v in s7.values())
    bad_prime = {k: v['gram_ranks'] for k, v in s7.items() if len(set(v['gram_ranks'].values())) > 1}
    res.part('N=7 screen: exact full-alpha kernels and summary', PASS if exact_all and got == exp else FAIL,
             measured=got, expected=exp, bad_prime_gram_ranks=bad_prime,
             summary=f"100/100 kernels exact ({'yes' if exact_all else 'NO'}); essential dims "
                     f"{min(got['essential_histogram'])}..{max(got['essential_histogram'])}; {got['with_edges']} with free "
                     f"edges; {got['without_edges_higher_phase']} of the rest have higher-Z phases; "
                     f"{got['joint_cubes']} with a joint cube; matches LU3: {got == exp}")
    rid7 = by_id(r7)
    b5, b2 = rid7['N7_s0507_i005'], rid7['N7_s0507_i002']
    T, _, _ = fe.lu_columns(b5)
    W = fe.walsh(7)
    J5, _ = build_jacobian(b5)
    pz = fe.phase_column(W[52])        # Z1 Z2 Z4
    az = fe.amplitude_column(W[114])   # Z0 Z1 Z2 Z5
    Q = np.c_[T, *[ising_direction(7, i, j)[:, None] for i, j in itertools.combinations(range(7), 2)]]
    P = np.c_[T, np.r_[np.zeros((128, 128), np.int64), W.T]]
    ce = {str(q): dict(quadratic_plus_local=modular_rank(Q, q), plus_higher=modular_rank(np.c_[Q, pz], q),
                       diagonal_plus_local=modular_rank(P, q), plus_amplitude=modular_rank(np.c_[P, az], q))
          for q in PRIMES}
    ok = (not fe.free_edges(b5)[0] and not (J5 @ pz).any() and not (J5 @ az).any() and
          all(v['plus_higher'] == v['quadratic_plus_local'] + 1 and v['plus_amplitude'] == v['diagonal_plus_local'] + 1
              for v in ce.values()))
    nj = fe.toggle_scores(b2, [(0, 4), (1, 6)])
    jj = fe.toggle_scores(b2, [(0, 4), (0, 6)])
    res.part('N=7 counterexamples: higher-Z and amplitude directions; non-joint edges',
             PASS if ok and nj == [0, 0, 0, 12] and jj == [0, 0, 0, 0] else FAIL, blind7_005=ce,
             blind7_002_corners={'(0,4),(1,6)': nj, '(0,4),(0,6)': jj},
             summary=f"N7_s0507_i005 has no free edge; Z1Z2Z4 phase {ce['1009']['quadratic_plus_local']}->"
                     f"{ce['1009']['plus_higher']}, Z0Z1Z2Z5 amplitude {ce['1009']['diagonal_plus_local']}->"
                     f"{ce['1009']['plus_amplitude']}; N7_s0507_i002 corners {nj} vs {jj}")
    psi5 = build_state(b5)
    d_hi = dense_family(psi5, [[1, 2, 4]], 'phase', [(0,), (.3,), (.8,)], 11)
    d_am = dense_family(psi5, [[0, 1, 2, 5]], 'amplitude', [(0,), (.2,), (.6,)], 12)
    ok = all(d['max_ame_error'] < TOL and d['max_norm_error'] < 1e-12 and d['J_range'] > 1e-4 and d['random_U6_error'] < 1e-11
             for d in (d_hi, d_am))
    res.part('N=7 counterexample families, dense', PASS if ok else FAIL, higher_Z=d_hi, amplitude=d_am,
             summary=f"AME {max(d_hi['max_ame_error'], d_am['max_ame_error']):.1e}; J moves by "
                     f"{d_hi['J_range']:.4f} (Z1Z2Z4) and {d_am['J_range']:.4f} (amplitude)")

    # ---- steered two-parameter N = 7 family
    stored = json.loads((DATA / 'steered_7_6.jsonl').read_text().splitlines()[0])
    regen = steer(7, stored['seed'], stored['index'] + 1)[-1]
    same = bool(regen['hits']) and all(regen[k] == stored[k] for k in ('G', 'B', 'H', 'C', 'S', 'target_edges'))
    edges = [tuple(e) for e in stored['target_edges']]
    corners = fe.toggle_scores(stored, edges)
    T, _, _ = fe.lu_columns(stored)
    Js, _ = build_jacobian(stored)
    cols = np.c_[T, *[ising_direction(7, i, j)[:, None] for i, j in edges]]
    ranks = {str(q): [modular_rank(T, q), modular_rank(cols, q)] for q in PRIMES}
    exact_ok = same and corners == [0, 0, 0, 0] and not (Js @ cols).any() and all(v == [18, 20] for v in ranks.values())
    dense = dense_family(build_state(stored), [list(e) for e in edges], 'phase',
                         [(0, 0), (.23, 0), (0, .31), (.23, .31), (.7, -.4)], 673, jac_point=(.23, .31))
    sv = dense['invariant_jacobian_singular_values']
    dense_ok = dense['max_ame_error'] < TOL and dense['random_U6_error'] < 1e-11 and min(sv) > 1e-2
    res.part('steered two-parameter N=7 family', PASS if exact_ok and dense_ok else FAIL,
             regenerated=same, edges=[list(e) for e in edges], corner_scores=corners, local_and_appended_ranks=ranks,
             dense=dense,
             summary=f"{stored['id']} regenerated: {same}; corners {corners}; local rank 18 -> 20; dense AME "
                     f"{dense['max_ame_error']:.1e}; J Jacobian singular values {sv[0]:.4f}, {sv[1]:.4f}")

    # ---- Shi 16-branch phase family
    st = fe.shi_support_test()
    X, C, tags = fe.shi_support_model()
    rows_w = [np.all(X[:, A] == u, axis=1).astype(np.int64) for A in itertools.combinations(range(7), 3)
              for u in digits(2, 3)]
    weight_rank = mrank(np.array(rows_w))
    Tl = np.c_[np.ones(16, np.int64), 1 - 2 * X]
    local = mrank(Tl)
    V, rr, basis = Tl.copy(), local, []
    for i, j in itertools.combinations(range(7), 2):
        v = (1 - 2 * X[:, i]) * (1 - 2 * X[:, j])
        if mrank(np.c_[V, v]) > rr:
            V, rr = np.c_[V, v], rr + 1
            basis.append([i, j])
    higher = None
    for mask in range(1, 128):
        v = 1 - 2 * ((X @ digits(2, 7)[mask]) % 2)
        if mrank(np.c_[V, v]) > rr:
            V, rr, higher = np.c_[V, v], rr + 1, np.flatnonzero(digits(2, 7)[mask]).tolist()
            break
    exact_ok = (st['binary_pairs'] == 112 and not st['allowed_offdiagonal'] and st['cut_ranks'] == [3]
                and weight_rank == 16 and local == 8 and rr == 16 and len(basis) == 7)
    res.part('Shi 16-branch phases: exact support model', PASS if exact_ok else FAIL,
             support=st | dict(weight_rank=weight_rank, local_phase_rank=local), edge_basis=basis, higher_Z=higher,
             summary=f"{st['binary_pairs']} binary pairs, {len(st['allowed_offdiagonal'])} soluble: all 16 phases free; "
                     f"weights fixed (rank {weight_rank}); local phases {local}; 7 edges + Z{higher} give 16: 8 essential")
    pts = [np.zeros(16), np.random.default_rng(1).uniform(0, 2 * np.pi, 16)]
    if args.full:
        pts += [np.random.default_rng(s).uniform(0, 2 * np.pi, 16) for s in (2, 3)]
    tang = [fe.shi_full_lu_tangent(p) for p in pts]
    ok = all(t['rank_LU'] == 246 and t['essential'] == 8 and t['smallest_kept_ratio'] > 1e-3 and
             t['largest_dropped_ratio'] < 1e-12 for t in tang)
    res.part('Shi: 8 essential directions modulo the full local U(6) tangent (numerical)', PASS if ok else FAIL,
             points=len(pts), results=tang,
             summary='; '.join(f"rank {t['rank_LU']} -> {t['rank_with_phases']} (gap {t['smallest_kept_ratio']:.1e} vs "
                               f"{t['largest_dropped_ratio']:.1e})" for t in tang))
    gens = basis + [higher]
    shi_points = [np.zeros(8), np.arange(1, 9) * .1, np.array([.31, -.27, .42, -.39, .51, -.14, .07, .25])]
    d_shi = dense_family(fe.shi_state(), gens, 'phase', shi_points, 8753)
    ok = d_shi['max_ame_error'] < TOL and d_shi['J_range'] > 1e-3 and d_shi['random_U6_error'] < 1e-11
    res.part('Shi eight-angle family, dense', PASS if ok else FAIL, generators=gens, dense=d_shi,
             summary=f"AME {d_shi['max_ame_error']:.1e} at 3 eight-angle points; J {d_shi['J_values'][0]:.6f} -> "
                     f"{d_shi['J_values'][-1]:.6f}; U(6) control {d_shi['random_U6_error']:.1e}")
    res.data['N9_rule'] = rows
    return res.finish()


if __name__ == '__main__':
    raise SystemExit(main())
