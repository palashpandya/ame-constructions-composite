"""Exact finite-field algebra for the mixed binary/ternary phase ansatz.

The functions are copied without change of logic, so that the constructor
regenerates the published records bit for bit from (N, d, seed, index).

The state is
  psi(x, y) = (2p)^(-N/2) (-1)^q_G(x) omega^(q_C(y) + x^T B y + q_H(x)),
with q_M(v) = sum_{i<j} M_ij v_i v_j, omega = exp(2 pi i / p), p = 3.
Matrices act on column vectors; rows of B label binary controls.
H and the nonzero rows of B are restricted to a sampled set S.
"""
from __future__ import annotations

import itertools
import time
from dataclasses import dataclass

import numpy as np


def digits(p, n):
    return np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int64)


def rref(a, p):
    a = np.array(a, dtype=np.int64, copy=True) % p
    m, n = a.shape
    piv = []
    for c in range(n):
        candidates = np.flatnonzero(a[len(piv):, c])
        if not len(candidates):
            continue
        r = len(piv)
        j = r + candidates[0]
        a[[r, j]] = a[[j, r]]
        a[r] = a[r] * pow(int(a[r, c]), -1, p) % p
        for j in range(m):
            if j != r and a[j, c]:
                a[j] = (a[j] - a[j, c] * a[r]) % p
        piv.append(c)
        if len(piv) == m:
            break
    return a, piv


def rank(a, p):
    return len(rref(a, p)[1])


def nullspace(a, p):
    rr, piv = rref(a, p)
    n = rr.shape[1]
    basis = []
    for j in range(n):
        if j not in piv:
            v = np.zeros(n, dtype=np.int64)
            v[j] = 1
            v[piv] = -rr[:len(piv), j] % p
            basis.append(v)
    return np.array(basis, dtype=np.int64).reshape(-1, n)


def batch_rank(a, p):
    """Ranks of a stack of small rectangular matrices over a prime field."""
    a = np.array(a, dtype=np.int64, copy=True) % p
    size, m, n = a.shape
    ranks = np.zeros(size, dtype=np.int64)
    idx = np.arange(size)
    for c in range(n):
        candidates = (np.arange(m)[None, :] >= ranks[:, None]) & (a[:, :, c] != 0)
        active = candidates.any(axis=1)
        ids = idx[active]
        if not len(ids):
            continue
        j = candidates[active].argmax(axis=1)
        rr = ranks[active]
        tmp = a[ids, rr].copy()
        a[ids, rr] = a[ids, j]
        a[ids, j] = tmp
        inv = np.array([pow(i, -1, p) if i else 0 for i in range(p)])
        a[ids, rr] = a[ids, rr] * inv[a[ids, rr, c]][:, None] % p
        factors = a[ids, :, c].copy()
        factors[np.arange(len(ids)), rr] = 0
        a[ids] = (a[ids] - factors[:, :, None] * a[ids, rr][:, None, :]) % p
        ranks[ids] += 1
    return ranks


@dataclass
class Cuts:
    N: int

    def __post_init__(self):
        self.k = self.N // 2
        self.A = np.array(list(itertools.combinations(range(self.N), self.k)))
        self.T = np.array([[i for i in range(self.N) if i not in a] for a in self.A])

    def cross(self, a):
        return a[self.T[:, :, None], self.A[:, None, :]]

    def profile(self, a, p):
        return batch_rank(self.cross(a), p)


def random_graph(N, p, rng):
    a = np.triu(rng.integers(p, size=(N, N)), 1)
    return (a + a.T) % p


def sample_full_graph(N, p, rng, *, max_steps=20000):
    """Anneal cut-rank deficits, using only N,p and random bits.

    Returning graphs are conditioned, not uniform draws from graph space.
    No experiment should silently count annealing steps as independent samples.
    """
    cuts = Cuts(N)
    edges = list(itertools.combinations(range(N), 2))
    C = random_graph(N, p, rng)
    def score(a):
        return int(np.sum(p ** (cuts.k - cuts.profile(a, p)) - 1))
    cur = score(C)
    best = cur
    start = time.perf_counter()
    for step in range(max_steps + 1):
        if cur == 0:
            return C, {"steps": step, "seconds": time.perf_counter()-start, "best": 0}
        if step == max_steps:
            break
        i, j = edges[rng.integers(len(edges))]
        old = C[i, j]
        C[i, j] = C[j, i] = (old + rng.integers(1, p)) % p
        new = score(C)
        temp = 0.25 + 2.0 * (1 - (step % 2000) / 2000)
        if new <= cur or rng.random() < np.exp((cur-new)/temp):
            cur = new
            best = min(best, new)
        else:
            C[i, j] = C[j, i] = old
    return None, {"steps": max_steps, "seconds": time.perf_counter()-start, "best": best}


class PhaseGate:
    """Exact zero test for flat quadratic phase states with full-cut-rank C.

    For every cut and signed binary difference d, solve C_TA delta=-B_AT^t d.
    If soluble, an external bit j must have (G_TA supp(d))_j=1 AND
    (H_TA d+B_TA delta)_j=0.  Otherwise that off-diagonal marginal is nonzero.
    p=3 represents signed differences as all field elements; for p>3 only
    {0,1,-1} are enumerated.  A score of zero is an exact AME certificate.
    """
    def __init__(self, C, p):
        self.C = np.array(C, dtype=np.int64)
        self.N = len(C)
        self.p = int(p)
        self.cuts = Cuts(self.N)
        self.k = self.cuts.k
        if np.any(self.cuts.profile(C, p) != self.k):
            raise ValueError("C must have full balanced cut rank")
        self.d = np.array(list(itertools.product((0, 1, -1), repeat=self.k)), dtype=np.int64)[1:]
        # product order starts with all-zero, so [1:] removes it exactly.
        self.eta = (self.d != 0).astype(np.int64)
        self.L, self.Q = [], []
        for a in self.cuts.cross(C):
            rr, piv = rref(a.T, p)
            selected = piv[:self.k]
            square = a[selected]
            inv, piv2 = rref(np.c_[square, np.eye(self.k, dtype=np.int64)], p)
            assert piv2[:self.k] == list(range(self.k))
            left = np.zeros((self.k, self.N-self.k), dtype=np.int64)
            left[:, selected] = inv[:, self.k:]
            assert np.array_equal(left @ a % p, np.eye(self.k, dtype=np.int64))
            self.L.append(left)
            self.Q.append((np.eye(self.N-self.k, dtype=np.int64)-a@left) % p)
        self.L, self.Q = np.array(self.L), np.array(self.Q)

    def ternary(self, B, H):
        bat = B[self.cuts.A[:, :, None], self.cuts.T[:, None, :]].transpose(0, 2, 1)
        delta_map = -np.einsum('cij,cjk->cik', self.L, bat) % self.p
        obstruction = np.einsum('cij,cjk->cik', self.Q, bat) % self.p
        soluble = np.all(np.einsum('ctk,dk->cdt', obstruction, self.d) % self.p == 0, axis=-1)
        e = (self.cuts.cross(H) + np.einsum('cij,cjk->cik', self.cuts.cross(B), delta_map)) % self.p
        allowed = np.einsum('ctk,dk->cdt', e, self.d) % self.p == 0
        return soluble, allowed

    def binary(self, G):
        return np.einsum('ctk,dk->cdt', self.cuts.cross(G), self.eta) % 2 != 0

    def violations(self, G, B, H):
        soluble, allowed = self.ternary(B, H)
        return soluble & ~np.any(allowed & self.binary(G), axis=-1)

    def score(self, G, B, H):
        return int(self.violations(G, B, H).sum())


def graph_code(G, S):
    """Binary stabilizers on F=S^c; graph generators have +1 eigenvalue."""
    N = len(G)
    free = np.array([i for i in range(N) if i not in S], dtype=np.int64)
    return np.c_[np.eye(N, dtype=np.int64)[free], G[free]]


def sample_graph_code(N, S, rng, max_steps=20000):
    """Construct a binary graph encoder whose F generators have high weight."""
    free = np.array([i for i in range(N) if i not in S], dtype=np.int64)
    xs = np.zeros((2**len(free)-1, N), dtype=np.int64)
    xs[:, free] = digits(2, len(free))[1:]
    edges = [(i, j) for i, j in itertools.combinations(range(N), 2) if i in free or j in free]
    G = random_graph(N, 2, rng)
    def score(a):
        z = xs @ a % 2
        wt = ((xs != 0) | (z != 0)).sum(axis=1)
        return int(np.maximum(N//2+1-wt, 0).sum())
    cur = score(G)
    best = cur
    for step in range(max_steps+1):
        if cur == 0:
            return G, {'steps': step, 'best': best}
        if step == max_steps:
            break
        i, j = edges[rng.integers(len(edges))]
        G[i, j] ^= 1
        G[j, i] ^= 1
        new = score(G)
        temp = 0.03 + 0.6*(1-(step % 1000)/1000)
        if new <= cur or rng.random() < np.exp((cur-new)/temp):
            cur = new
            best = min(best, new)
        else:
            G[i, j] ^= 1
            G[j, i] ^= 1
    return None, {'steps': max_steps, 'best': best}


def matrices_json(G, B, H, C, S=None):
    ans = {name: a.tolist() for name, a in zip(("G", "B", "H", "C"), (G, B, H, C))}
    if S is not None:
        ans["S"] = np.asarray(S).tolist()
    return ans
