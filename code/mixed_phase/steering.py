"""Blind joint-corner constructor (steering): require a whole Boolean cube of graph toggles.

By the Boolean-corner theorem (README, LU3), independent angles on m
edges preserve AME iff all 2^m toggled graphs pass the exact cut equations, so a success
certifies an m-parameter family for every choice of angles.  No saved state is read.
"""
from __future__ import annotations

import itertools
import time

import numpy as np

from .algebra import Cuts, PhaseGate, digits, graph_code, matrices_json, nullspace, sample_full_graph, sample_graph_code
from .constructor import CoreCover, HEnumerator, PairCSP
from .free_edges import variants


class UnionCore(CoreCover):
    def __init__(self, C, Gs, S):
        self.C, self.G, self.S = np.array(C), np.array(Gs[0]), np.sort(S)
        self.N = len(C)
        self.cuts = Cuts(self.N)
        cons = {}
        for G in Gs:
            for A, T in zip(self.cuts.A, self.cuts.T):
                ker = nullspace(G[np.ix_(T, A)], 2)
                q = nullspace(C[np.ix_(T, A)].T, 3)[0]
                for eta in digits(2, len(ker))[1:] @ ker % 2:
                    cons[tuple(A) + tuple(eta)] = (A, T, eta, q)
        self.constraints = list(cons.values())
        self.m = len(self.constraints)
        if self.m >= 63:
            raise ValueError('signature cap')
        self.domains, self.vectors, self.patterns, self.by_mask = [], [], [], []
        for i in self.S:
            forms = np.zeros((self.m, self.N), np.int64)
            for c, (A, T, eta, q) in enumerate(self.constraints):
                idx = np.flatnonzero(A == i)
                if len(idx) and eta[idx[0]]:
                    forms[c, T] = q
            pivot = np.flatnonzero(C[i])[0]
            columns = [j for j in range(self.N) if j not in (i, pivot)]
            vecs = np.zeros((3 ** len(columns), self.N), np.int64)
            vecs[:, columns] = digits(3, len(columns))
            pats = (vecs @ forms.T % 3 != 0).astype(np.int64) @ (2 ** np.arange(self.m))
            unique = np.unique(pats)
            self.domains.append(unique.tolist())
            self.vectors.append(vecs)
            self.patterns.append(pats)
            self.by_mask.append({int(v): np.flatnonzero(pats == v) for v in unique})
        self.covers = self._join()


class UnionCSP(PairCSP):
    def __init__(self, core, gate, Gs):
        self.Gs = Gs
        super().__init__(core, gate, Gs[0])
        es = [HEnumerator(gate, g, core.S) for g in Gs]
        e = es[0]
        for field in ('ce', 'de', 'A', 'T', 'd', 'candidates', 'coeff', 'hphase'):
            setattr(e, field, np.concatenate([getattr(x, field) for x in es], axis=0))
        self.enumerator = e

    def _table(self, i, j):
        tables = []
        count = 0
        old = self.G
        for g in self.Gs:
            self.G = g
            t, n = super()._table(i, j)
            tables.append(t)
            count += n
        self.G = old
        return np.bitwise_and.reduce(tables), count


def choose_cube(N, S, G, rng):
    cuts = Cuts(N)
    if N == 9:
        choices = []
        for bits in digits(2, 6):
            g = G.copy()
            for (i, j), v in zip(itertools.combinations(S, 2), bits):
                g[i, j] = g[j, i] = v
            score = int(np.count_nonzero(cuts.profile(g, 2) < 4))
            if score == 18:
                for e in itertools.combinations(S, 2):
                    gs = variants(g, [e])
                    if np.count_nonzero(cuts.profile(gs[1], 2) < 4) == 18:
                        choices.append((g, [e], gs))
        return choices[rng.integers(len(choices))] if choices else None
    # N=7: two edges, high-weight graph codes at all four corners.
    best = 1000
    choices = []
    coeff = digits(2, N - len(S))[1:]
    for e in itertools.combinations(itertools.combinations(range(N), 2), 2):
        gs = variants(G, e)
        ok = True
        for g in gs:
            h = coeff @ graph_code(g, S) % 2
            if np.any(((h[:, :N] != 0) | (h[:, N:] != 0)).sum(1) <= N // 2):
                ok = False
                break
        if not ok:
            continue
        score = sum(np.count_nonzero(cuts.profile(g, 2) < 3) for g in gs)
        if score < best:
            best = score
            choices = []
        if score == best:
            choices.append((G.copy(), list(e), gs))
    return choices[rng.integers(len(choices))] if choices else None


def steer(N, seed=30311, attempts=20):
    """Run the steering constructor; stop at the first success.  Returns all attempt records."""
    records = []
    rng = np.random.default_rng([seed, N])
    S = np.arange(N - 5)
    for index in range(attempts):
        t = time.perf_counter()
        C, cm = sample_full_graph(N, 3, rng, max_steps=30000)
        r = dict(N=N, index=index, seed=seed, C_search=cm, hits=0)
        if C is not None:
            G, gm = sample_graph_code(N, S, rng)
            if G is not None:
                choice = choose_cube(N, S, G, rng)
                if choice is not None:
                    G, edges, Gs = choice
                    r['target_edges'] = [[int(i), int(j)] for i, j in edges]
                    try:
                        core = UnionCore(C, Gs, S)
                        r.update(core_constraints=core.m, covers=len(core.covers))
                        if core.covers:
                            solver = UnionCSP(core, PhaseGate(C, 3), Gs)
                            B, H = solver.solve(rng, max_candidates=10000, max_nodes=300000)
                            r.update(nodes=solver.nodes, candidates=solver.candidates)
                            if B is not None:
                                scores = [PhaseGate(C, 3).score(g, B, H) for g in Gs]
                                assert max(scores) == 0
                                r.update(matrices_json(G, B, H, C, S), hits=1, corner_scores=scores)
                    except ValueError as e:
                        r['excluded'] = str(e)
        r['seconds'] = time.perf_counter() - t
        records.append(r)
        if r['hits']:
            break
    return records
