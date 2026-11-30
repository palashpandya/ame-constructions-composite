"""Exact AME certificate of a mixed phase record.

For the flat quadratic phase state of records.build_state, the reduced state on
a balanced cut A (|A| = k = floor(N/2), T = complement) is maximally mixed iff
for every signed binary difference d in {0,+1,-1}^k minus 0 with a solution
delta of C_TA delta = -B_AT^T d over F3, some external site j in T has
  (G_TA eta)_j = 1 (mod 2)  and  (H_TA d + B_TA delta)_j = 0 (mod 3),
with eta = 1{d != 0}.  When C_TA has full column rank k on every balanced cut,
delta is unique and the u = v diagonal is automatically flat.  algebra.PhaseGate
evaluates exactly these conditions with integer arithmetic; score 0 is an exact
certificate (MP REPORT.md, "The exact cut equations").
"""
from __future__ import annotations


import numpy as np

from .algebra import Cuts, PhaseGate, digits, rank
from .records import matrices


def binary_code_weights(G, S):
    """Weight enumerator of the binary graph code with generators (e_i | G_i), i not in S."""
    N = len(G)
    free = [i for i in range(N) if i not in set(S)]
    coeffs = digits(2, len(free))[1:]
    X = np.zeros((len(coeffs), N), dtype=np.int64)
    X[:, free] = coeffs
    Z = X @ G % 2
    w = ((X != 0) | (Z != 0)).sum(axis=1)
    return {int(k): int(v) for k, v in zip(*np.unique(w, return_counts=True))}


def certify(rec):
    """Recompute every certificate field from G, B, H, C alone."""
    G, B, H, C = matrices(rec)
    N = len(G)
    k = N // 2
    out = {}
    out['symmetric_zero_diagonal'] = bool(
        all(np.array_equal(M, M.T) and not np.diag(M).any() for M in (G, H, C)))
    out['entries_in_field'] = bool(G.min() >= 0 and G.max() <= 1 and
                                   all(M.min() >= 0 and M.max() <= 2 for M in (B, H, C)))
    support = sorted(set(np.flatnonzero(B.any(axis=1)).tolist()) |
                     set(np.flatnonzero(np.triu(H, 1).any(axis=0) | np.triu(H, 1).any(axis=1)).tolist()))
    S = sorted(rec.get('S', support))
    out['coupled_sites'] = S
    out['support_within_S'] = bool(set(support) <= set(S))
    cuts = Cuts(N)
    cut_ranks = cuts.profile(C, 3)
    out['balanced_cuts'] = int(len(cut_ranks))
    out['C_full_cut_rank_cuts'] = int((cut_ranks == k).sum())
    ok = out['symmetric_zero_diagonal'] and out['entries_in_field'] and out['support_within_S']
    if out['C_full_cut_rank_cuts'] == len(cut_ranks):
        gate = PhaseGate(C, 3)
        out['gate_conditions'] = int(len(cut_ranks) * len(gate.d))
        out['gate_violations'] = gate.score(G, B, H)
    else:
        out['gate_conditions'] = 0
        out['gate_violations'] = None
        ok = False
    out['B_rank'] = int(rank(B, 3))
    weights = binary_code_weights(G, S)
    out['binary_code_weights'] = {str(w): n for w, n in sorted(weights.items())}
    out['binary_code_min_weight'] = int(min(weights))
    out['binary_cut_rank_histogram'] = {str(int(r)): int(n) for r, n in
                                        zip(*np.unique(cuts.profile(G, 2), return_counts=True))}
    out['AME_certified'] = bool(ok and out['gate_violations'] == 0)
    return out


CERT_KEYS = ('C_full_cut_rank_cuts', 'balanced_cuts', 'gate_conditions', 'gate_violations',
             'B_rank', 'binary_code_min_weight', 'binary_code_weights', 'AME_certified')
