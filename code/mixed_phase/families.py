"""Ising-edge families psi(t) = exp(i t Z_i Z_j) psi_0 through flat AME states.

Generalised from the fixed
pair (4,8) of blind_09 to any pair (i, j) of coupled sites.

Here Z_i = (-1)^{x_i} on the binary digit of site i, so
  alpha_x(t) = alpha_x(0) exp(i t (-1)^{x_i + x_j}).
Certificate for all real t (certify):
  1. tangent: the column r = 0, s = (-1)^{x_i+x_j} is in the exact kernel of the
     integer Jacobian, and appending it to the trivial directions raises the
     certified kernel dimension by one (so the excess is exactly this direction);
  2. every cut correlation allowed by C_TA delta = -B_AT^T d is a Laurent
     polynomial in e^{it}; each coefficient (a sum of sixth roots of unity) is
     checked to vanish exactly, and diagonal correlations are t-independent.
     Hence psi(t) is AME for every real t.
Laurent invariant (laurent_coefficients): J(t) = sum_e (a_e + i sqrt(3) b_e) e^{iet}
with exact rational a_e, b_e for each partition.  A non-constant mean J(t) over
all partitions means that the family meets a continuum of LU classes, even
allowing party permutations.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np

from .algebra import digits
from .invariants import binary_sum, colors_for, klein, partitions, ternary_sum
from .tangent import H, K, build_jacobian, modular_rank, modular_rank_blocked, setup, trivial_directions


def certify(rec, pair, primes=(1009, 10007)):
    i, j = pair
    N, G, B, Q, C, X, exp, gate = setup(rec)
    m = 2 ** N
    f = (1 - 2 * X[:, i]) * (1 - 2 * X[:, j])
    Jac, metadata = build_jacobian(rec)
    T, names, info = trivial_directions(rec)
    extra = np.r_[np.zeros(m, np.int64), f]
    TT = np.c_[T, extra]
    residual_zero = not (Jac @ TT).any()
    gram = (Jac.T @ Jac).toarray()
    rank = max(modular_rank_blocked(gram, p) for p in primes)
    trivial = max(modular_rank(T, p) for p in primes)
    appended = max(modular_rank(TT, p) for p in primes)
    tangent_ok = residual_zero and appended == trivial + 1 and 2 * m - rank == appended
    # Exact all-t check of every allowed cut correlation.
    u = digits(2, N // 2)
    t = digits(2, N - N // 2)
    pw = 2 ** np.arange(N - 1, -1, -1)
    checked = groups = 0
    failures = 0
    for cut, (A, Rest) in enumerate(zip(gate.cuts.A, gate.cuts.T)):
        full = np.zeros((len(u), len(t), N), np.int64)
        full[:, :, A] = u[:, None, :]
        full[:, :, Rest] = t[None, :, :]
        ix = full @ pw
        for c, uu, vv, delta in metadata:
            if c != cut:
                continue
            delta = np.array(delta)
            iu, iv = ix[uu], ix[vv]
            phase = (exp[iu] - exp[iv] + 2 * (t @ B[np.ix_(Rest, A)] @ delta)) % 6
            difference = f[iu] - f[iv]
            checked += 1
            if uu == vv:
                failures += int(np.any(difference != 0) or np.any(phase != 0))
                continue
            for e in np.unique(difference):
                sel = difference == e
                failures += int(H[phase[sel]].sum() != 0 or K[phase[sel]].sum() != 0)
                groups += 1
    return dict(pair=list(pair), real_variables=2 * m, gram_rank_lower_bound=int(rank),
                trivial_rank=int(trivial), appended_rank=int(appended),
                exact_kernel_dimension=int(2 * m - rank) if tangent_ok else None,
                exact_jacobian_residual_zero=bool(residual_zero), tangent_certified=bool(tangent_ok),
                cut_correlations_checked=checked, laurent_groups_checked=groups,
                laurent_group_failures=failures,
                all_real_t_certified=bool(failures == 0 and checked > 0),
                free_sites=info['free_binary_sites'], coupled_sites=info['coupled_sites'])


def laurent_coefficients(rec, colors, pair):
    """Exact Laurent coefficients {e: (a_e, b_e)} of J(t) for one partition."""
    pi, pj = pair
    G, B, Hm, C = [np.array(rec[k], dtype=np.int64) for k in ('G', 'B', 'H', 'C')]
    N = len(G)
    n = 4 * N
    HH = np.triu(Hm, 1)
    S = np.flatnonzero(B.any(1) | HH.any(0) | HH.any(1)).tolist()
    if pi not in S or pj not in S:
        raise ValueError('family pair must consist of coupled sites')
    active = [r * N + i for r in range(4) for i in S]
    lookup = {v: i for i, v in enumerate(active)}
    m = len(active)
    A2 = np.zeros((n, n), np.int64)
    A3 = A2.copy()
    L = np.zeros((n, m), np.int64)
    QH = np.zeros((m, m), np.int64)
    for i in range(N):
        for j in range(i + 1, N):
            for r in range(4):
                for sign, rr, ss in ((1, r, r), (-1, r ^ int(colors[i]), r ^ int(colors[j]))):
                    a, b = rr * N + i, ss * N + j
                    A2[a, b] = (A2[a, b] + G[i, j]) % 2
                    A2[b, a] = A2[a, b]
                    A3[a, b] += sign * C[i, j]
                    A3[b, a] += sign * C[i, j]
                    if HH[i, j]:
                        QH[lookup[a], lookup[b]] += sign * HH[i, j]
    for i in S:
        for j in range(N):
            for r in range(4):
                L[r * N + j, lookup[r * N + i]] += B[i, j]
                L[(r ^ int(colors[j])) * N + j, lookup[(r ^ int(colors[i])) * N + i]] -= B[i, j]
    Q2, l2, c2, E2, b2, pow2 = binary_sum(A2, active)
    Q3, E3, rank3, legendre = ternary_sum(A3, L)
    X = digits(2, m)
    if len(E2):
        X = X[np.all((X @ E2.T + b2) % 2 == 0, axis=1)]
    if len(E3):
        X = X[np.all(X @ E3.T % 3 == 0, axis=1)]
    signs = 1 - 2 * ((np.einsum('xi,ij,xj->x', X, Q2, X) + X @ l2 + c2) % 2)
    phase = np.einsum('xi,ij,xj->x', X, (Q3 + QH) % 3, X) % 3
    exponent = np.zeros(len(X), np.int64)
    for r in range(4):
        exponent += (1 - 2 * X[:, lookup[r * N + pi]]) * (1 - 2 * X[:, lookup[r * N + pj]])
        exponent -= ((1 - 2 * X[:, lookup[(r ^ int(colors[pi])) * N + pi]]) *
                     (1 - 2 * X[:, lookup[(r ^ int(colors[pj])) * N + pj]]))
    result = {}
    sign = legendre * (-1) ** (rank3 // 2)
    scale = 6 ** (N - 1)
    for e in np.unique(exponent):
        counts = [int(signs[(exponent == e) & (phase == q)].sum()) for q in range(3)]
        a = Fraction(2 * counts[0] - counts[1] - counts[2], 2)
        b = Fraction(counts[1] - counts[2], 2)
        if rank3 % 2 == 0:
            factor = Fraction(sign * 2 ** pow2 * 3 ** (n - rank3 // 2) * scale, 6 ** (4 * N))
            re, im = factor * a, factor * b
        else:
            factor = Fraction(sign * 2 ** pow2 * 3 ** (n - (rank3 + 1) // 2) * scale, 6 ** (4 * N))
            re, im = -3 * factor * b, factor * a
        if re or im:
            result[int(e)] = (re, im)
    for e, (re, im) in result.items():
        assert result.get(-e, (0, 0)) == (re, -im), 'J(t) must be real'
    return result


def value(coeffs, t):
    return float(sum(complex(float(a), np.sqrt(3) * float(b)) * np.exp(1j * t * e)
                     for e, (a, b) in coeffs.items()).real)


def serialize(c):
    return {str(e): dict(real=str(a), imag_sqrt3=str(b)) for e, (a, b) in sorted(c.items())}


def root_point_record(rec, pair):
    """Quadratic phase record equal to psi(pi/12) up to one-site phases (same J)."""
    i, j = pair
    r = {k: np.array(rec[k], dtype=np.int64).copy() for k in ('G', 'B', 'H', 'C')}
    # exp(i pi/12 (-1)^{x_i+x_j}) = e^{i pi/12} e^{-i pi x_i/6} e^{-i pi x_j/6} (-1)^{x_i x_j} w^{2 x_i x_j}
    r['G'][i, j] = r['G'][j, i] = (r['G'][i, j] + 1) % 2
    r['H'][i, j] = r['H'][j, i] = (r['H'][i, j] + 2) % 3
    return {k: v.tolist() for k, v in r.items()}


def mean_polynomial(rec, pair, root_check=True):
    """Laurent polynomial of every partition's J(t) and of the partition mean.

    With root_check, each feature evaluated at t = pi/12 is compared exactly with
    the independent klein() value of root_point_record (all coefficients have
    exponents divisible by 4, so the value lies in Q(sqrt(-3))).
    """
    N = len(rec['G'])
    root = root_point_record(rec, pair) if root_check else None
    mean, features = {}, []
    root_failures = 0
    parts = list(partitions(N))
    for a, B, E in parts:
        colors = colors_for(N, a, B)
        cc = laurent_coefficients(rec, colors, pair)
        for e, (re, im) in cc.items():
            old = mean.get(e, (Fraction(0), Fraction(0)))
            mean[e] = (old[0] + re / len(parts), old[1] + im / len(parts))
        features.append(dict(A=a, B=list(B), E=list(E), coefficients=serialize(cc)))
        if root_check:
            actual = klein(root, colors)[0] * 6 ** (N - 1)
            re = im = Fraction(0)
            for e, (a_, b_) in cc.items():
                if e % 4:
                    root_failures += 1
                    continue
                h, k = Fraction(int(H[(e // 4) % 6]), 2), Fraction(int(K[(e // 4) % 6]), 2)
                re += a_ * h - 3 * b_ * k
                im += a_ * k + b_ * h
            root_failures += int(im != 0 or re != actual)
    mean = {e: v for e, v in mean.items() if v != (0, 0)}
    derivative = -2 * sum(e * b for e, (a, b) in mean.items() if e > 0)   # d mean_J/dt at 0, / sqrt(3)
    return dict(mean=serialize(mean), mean_nonconstant=any(e != 0 for e in mean),
                mean_at_0=str(sum(a for a, b in mean.values())),
                mean_derivative_at_0_over_sqrt3=str(derivative),
                root_check_features=len(parts) if root_check else 0,
                root_check_failures=root_failures, features=features)


def mean_lower_bound(mean_serialized):
    """Rigorous lower bound on mean J(t) over all real t: a_0 - sum_{e != 0} |c_e|.

    |c_e| = sqrt(a^2 + 3 b^2) is bounded above by a rational via an upper bound
    of the square root (Fraction arithmetic, no floating point).
    """
    from math import isqrt
    coeffs = {int(e): (Fraction(v['real']), Fraction(v['imag_sqrt3'])) for e, v in mean_serialized.items()}
    bound = coeffs.get(0, (Fraction(0), 0))[0]
    for e, (a, b) in coeffs.items():
        if e == 0:
            continue
        sq = a * a + 3 * b * b
        den = 10 ** 12
        up = Fraction(isqrt(int(sq * den * den)) + 1, den)       # >= sqrt(sq)
        bound -= up
    return bound
