"""Blind certifying constructor for AME(N,6), N in {7, 9}.

The code is taken from the research implementation without change of logic, so outputs reproduce bit for bit.

Scientific inputs are N and d only; seeds and limits control a reproducible
bounded search.  No known state is read.  Steps:
1. anneal a ternary graph C until it has full rank k = floor(N/2) on every
   balanced cut (the full-cut-rank gate);
2. anneal a binary graph code whose free-site generators have weight > k;
3. solve the coupling B row by row by an exact cover of binary cut-kernel
   constraints, then a pairwise compatibility CSP, and solve the logical
   ternary phases H; every success is certified with PhaseGate (score 0).
An exhausted bounded attempt is a miss, never an exclusion theorem.
"""
from __future__ import annotations

import itertools
import time

import numpy as np

from .algebra import (Cuts, PhaseGate, digits, matrices_json, nullspace, rank,
                      sample_full_graph, sample_graph_code)


class CoreCover:
    def __init__(self, C, G, S):
        self.C, self.G, self.S = np.array(C), np.array(G), np.sort(S)
        self.N = len(C)
        self.cuts = Cuts(self.N)
        self.constraints = []
        assert self.N % 2 == 1
        for A, T in zip(self.cuts.A, self.cuts.T):
            ker = nullspace(G[np.ix_(T, A)], 2)
            qs = nullspace(C[np.ix_(T, A)].T, 3)
            assert len(qs) == 1
            for eta in digits(2, len(ker))[1:] @ ker % 2:
                self.constraints.append((A, T, eta, qs[0]))
        self.m = len(self.constraints)
        if self.m >= 63:
            raise ValueError('too many defect constraints for uint64 exact-cover masks')
        self.domains = []
        self.vectors = []
        self.patterns = []
        self.by_mask = []
        for i in self.S:
            forms = np.zeros((self.m, self.N), dtype=np.int64)
            for c, (A, T, eta, q) in enumerate(self.constraints):
                idx = np.flatnonzero(A == i)
                if len(idx) and eta[idx[0]]:
                    forms[c, T] = q
            # Two harmless row gauges: e_i and C_i.  They annihilate every form.
            pivot = np.flatnonzero(C[i])[0]
            columns = [j for j in range(self.N) if j not in (i, pivot)]
            vecs = np.zeros((3**len(columns), self.N), dtype=np.int64)
            vecs[:, columns] = digits(3, len(columns))
            pats = (vecs @ forms.T % 3 != 0).astype(np.int64) @ (2**np.arange(self.m))
            unique = np.unique(pats)
            self.domains.append(unique.tolist())
            self.vectors.append(vecs)
            self.patterns.append(pats)
            self.by_mask.append({int(v): np.flatnonzero(pats == v) for v in unique})
        self.covers = self._join()

    def _join(self):
        half = len(self.S)//2
        def combinations(domains):
            out = {}
            for choice in itertools.product(*domains):
                union = 0
                for x in choice:
                    if union & x:
                        break
                    union |= x
                else:
                    out.setdefault(union, []).append(choice)
            return out
        left = combinations(self.domains[:half])
        right = combinations(self.domains[half:])
        full = (1 << self.m)-1
        covers = []
        for mask, ls in left.items():
            rs = right.get(full ^ mask, [])
            for l in ls:
                for r in rs:
                    covers.append(l+r)
        return covers

    def sample_B(self, rng):
        if not self.covers:
            return None
        masks = self.covers[rng.integers(len(self.covers))]
        B = np.zeros((self.N, self.N), dtype=np.int64)
        for j, i in enumerate(self.S):
            choices = self.by_mask[j][masks[j]]
            B[i] = self.vectors[j][rng.choice(choices)]
        return B


class HEnumerator:
    def __init__(self, gate, G, S):
        self.gate, self.G, self.S = gate, G, np.sort(S)
        N, k = gate.N, gate.k
        self.edges = list(itertools.combinations(S, 2))
        binary = gate.binary(G)
        outside = ~np.isin(gate.cuts.T, S)
        ce, de = np.nonzero(~np.any(binary & outside[:, None, :], axis=-1))
        self.ce, self.de = ce, de
        self.A, self.T, self.d = gate.cuts.A[ce], gate.cuts.T[ce], gate.d[de]
        self.candidates = binary[ce, de] & np.isin(self.T, S)
        self.hvalues = digits(3, len(self.edges))
        coeff = np.zeros((len(ce), N-k, len(self.edges)), dtype=np.int8)
        for h, (i, j) in enumerate(self.edges):
            for t in range(N-k):
                coeff[:, t, h] += (self.T[:, t] == i) * np.sum(self.d*(self.A == j), axis=-1)
                coeff[:, t, h] += (self.T[:, t] == j) * np.sum(self.d*(self.A == i), axis=-1)
        self.coeff = coeff
        self.hphase = np.einsum('eth,vh->etv', coeff, self.hvalues).astype(np.int8) % 3
        self.lookup = np.array([[v == (-q)%3 for v in range(3)] for q in range(3)])

    def scores(self, B):
        return self.score_candidates(B, self.hvalues)

    def score_candidates(self, B, hvalues, event_indices=None):
        gate = self.gate
        ids = np.arange(len(self.ce)) if event_indices is None else event_indices
        A, T, d, ce = self.A[ids], self.T[ids], self.d[ids], self.ce[ids]
        rhs = np.einsum('ei,eit->et', d, B[A[:, :, None], T[:, None, :]])
        delta = -np.einsum('eij,ej->ei', gate.L[ce], rhs) % 3
        soluble = np.all(np.einsum('eij,ej->ei', gate.Q[ce], rhs) % 3 == 0, axis=-1)
        phase = np.einsum('etk,ek->et', B[T[:, :, None], A[:, None, :]], delta) % 3
        ii = np.flatnonzero(soluble)
        if hvalues is self.hvalues:
            hphase = self.hphase[ids[ii]]
        else:
            hphase = np.einsum('eth,vh->etv', self.coeff[ids[ii]], hvalues).astype(np.int8) % 3
        cancels = self.lookup[phase[ii, :, None], hphase] & self.candidates[ids[ii], :, None]
        return np.count_nonzero(~np.any(cancels, axis=1), axis=0)

    def best(self, B):
        scores = self.scores(B)
        j = int(np.argmin(scores))
        H = np.zeros_like(B)
        for (i, k), val in zip(self.edges, self.hvalues[j]):
            H[i, k] = H[k, i] = val
        return int(scores[j]), H


class PairCSP:
    def __init__(self, core, gate, G):
        self.core, self.gate, self.G = core, gate, G
        self.S = core.S
        self.s = len(self.S)
        self.ids = []
        self.rows = []
        self.domains = []
        for i in range(self.s):
            used_masks = set(c[i] for c in core.covers)
            ids = np.concatenate([core.by_mask[i][m] for m in sorted(used_masks)])
            # B_i and -B_i differ by a local binary relabeling and phase gauges.
            vec = core.vectors[i][ids]
            first = np.argmax(vec != 0, axis=1)
            keep = ~vec.any(axis=1) | (vec[np.arange(len(vec)), first] == 1)
            ids = ids[keep]
            self.ids.append(ids)
            self.rows.append(core.vectors[i][ids])
            patterns = core.patterns[i][ids]
            self.domains.append({m: np.flatnonzero(patterns == m) for m in used_masks})
        self.tables = {}
        self.nconditions = {}
        for i, j in itertools.combinations(range(self.s), 2):
            self.tables[i, j], self.nconditions[i, j] = self._table(i, j)
        self.nodes = 0
        self.candidates = 0
        self.reasons = {}
        self.enumerator = HEnumerator(gate, G, self.S)
        self.partial_events = {}
        self.partial_rejections = 0

    def hchoices(self, assigned):
        pairs = list(itertools.combinations(sorted(assigned), 2))
        choices = []
        for i, j in pairs:
            mask = self.tables[i, j][assigned[i], assigned[j]]
            choices.append([h for h in range(3) if mask & (1 << h)])
        hv = np.zeros((int(np.prod([len(c) for c in choices])), len(self.enumerator.edges)), dtype=np.int64)
        if choices:
            values = np.array(list(itertools.product(*choices)), dtype=np.int64)
            for col, (i, j) in enumerate(pairs):
                hcol = self.enumerator.edges.index((self.S[i], self.S[j]))
                hv[:, hcol] = values[:, col]
        return hv

    def partial_ok(self, assigned):
        key = tuple(sorted(assigned))
        if key not in self.partial_events:
            unknown = self.S[[i for i in range(self.s) if i not in assigned]]
            changed_unknown = np.any(np.isin(self.enumerator.A, unknown) & (self.enumerator.d != 0), axis=1)
            candidate_unknown = np.any(np.isin(self.enumerator.T, unknown) & self.enumerator.candidates, axis=1)
            self.partial_events[key] = np.flatnonzero(~changed_unknown & ~candidate_unknown)
        B = np.zeros((self.gate.N, self.gate.N), dtype=np.int64)
        for i, value in assigned.items():
            B[self.S[i]] = self.rows[i][value]
        scores = self.enumerator.score_candidates(B, self.hchoices(assigned), self.partial_events[key])
        return np.any(scores == 0)

    def _table(self, ii, jj):
        table = np.full((len(self.rows[ii]), len(self.rows[jj])), 7, dtype=np.uint8)
        count = 0
        for i, j, transpose in ((ii, jj, False), (jj, ii, True)):
            site_i, site_j = self.S[i], self.S[j]
            X, Y = self.rows[i], self.rows[j]
            for c, (A, T) in enumerate(zip(self.gate.cuts.A, self.gate.cuts.T)):
                if site_i not in A or site_j not in T:
                    continue
                eta = digits(2, self.gate.k)[1:]
                # All other changed coupled bits in A must be absent.
                other = np.isin(A, self.S) & (A != site_i)
                eta = eta[(eta[:, A == site_i].ravel() == 1) & ~eta[:, other].any(axis=1)]
                signature = eta @ self.G[np.ix_(T, A)].T % 2
                target = (T == site_j).astype(np.int64)
                if not np.any(np.all(signature == target, axis=1)):
                    continue
                count += 1
                rhs = X[:, T]
                soluble = np.all(rhs @ self.gate.Q[c].T % 3 == 0, axis=1)
                values = (rhs @ self.gate.L[c].T) @ Y[:, A].T % 3
                restriction = np.where(soluble[:, None], 1 << values, 7).astype(np.uint8)
                table &= restriction.T if transpose else restriction
        return table, count

    def compatibility(self, i, j):
        return self.tables[i, j] if i < j else self.tables[j, i].T

    def solve(self, rng, max_candidates=10000, max_nodes=1000000):
        if not self.core.covers:
            return None, None
        order = rng.permutation(len(self.core.covers))
        for c in order:
            masks = self.core.covers[c]
            domains = {i: self.domains[i][masks[i]] for i in range(self.s)}
            result = self._dfs({}, domains, rng, max_candidates, max_nodes)
            if result is not None:
                return result
            if self.candidates >= max_candidates or self.nodes >= max_nodes:
                break
        return None, None

    def _dfs(self, assigned, domains, rng, max_candidates, max_nodes):
        self.nodes += 1
        if self.candidates >= max_candidates or self.nodes >= max_nodes:
            return None
        if len(assigned) == 3 and domains and not self.partial_ok(assigned):
            self.partial_rejections += 1
            return None
        if not domains:
            self.candidates += 1
            B = np.zeros((self.gate.N, self.gate.N), dtype=np.int64)
            for i, val in assigned.items():
                B[self.S[i]] = self.rows[i][val]
            hvalues = self.hchoices(assigned)
            scores = self.enumerator.score_candidates(B, hvalues)
            if np.any(scores == 0):
                h = hvalues[np.flatnonzero(scores == 0)[0]]
                H = np.zeros_like(B)
                for (i, j), val in zip(self.enumerator.edges, h):
                    H[i, j] = H[j, i] = val
                assert self.gate.score(self.G, B, H) == 0
                self.reasons['success'] = self.reasons.get('success', 0)+1
                return B, H
            self.reasons['residual rejection'] = self.reasons.get('residual rejection', 0)+1
            return None
        i = min(domains, key=lambda j: len(domains[j]))
        for value in rng.permutation(domains[i]):
            new = {}
            for j, dom in domains.items():
                if i == j:
                    continue
                new[j] = dom[self.compatibility(i, j)[value, dom] != 0]
                if not len(new[j]):
                    break
            else:
                result = self._dfs(assigned | {i: int(value)}, new, rng, max_candidates, max_nodes)
                if result is not None:
                    return result
            if self.candidates >= max_candidates or self.nodes >= max_nodes:
                break
        return None


def propose(N, d, seed, index, max_candidates=10000):
    if N not in (7, 9) or d != 6:
        raise ValueError('The validated constructive presets are (7,6) and (9,6).')
    start = time.perf_counter()
    s = N-5
    rng = np.random.default_rng([seed, N, d, index])
    S = np.sort(rng.choice(N, s, replace=False))
    rec = {'N': N, 'd': d, 'seed': seed, 'index': index, 'S': S.tolist(),
           's': s, 'r2': N-s, 'max_candidates_per_phase': max_candidates, 'phases': []}
    C, cm = sample_full_graph(N, 3, rng, max_steps=30000)
    rec['C_search'] = cm
    if C is None:
        rec.update(hits=0, exhausted='C cap', seconds=time.perf_counter()-start)
        return rec
    G, gm = sample_graph_code(N, S, rng)
    rec['G_search'] = gm
    if G is None:
        rec.update(hits=0, exhausted='G cap', seconds=time.perf_counter()-start)
        return rec
    candidates = []
    for vals in digits(2, s*(s-1)//2):
        for (i, j), val in zip(itertools.combinations(S, 2), vals):
            G[i, j] = G[j, i] = val
        defect = int(np.sum(Cuts(N).profile(G, 2) < N//2))
        candidates.append((defect, vals.copy(), G.copy()))
    minimum = min(c[0] for c in candidates)
    choices = [c for c in candidates if c[0] == minimum]
    rec.update(binary_deficient_cuts=minimum, binary_phase_choices=len(choices))
    gate = PhaseGate(C, 3)
    for q in rng.permutation(len(choices)):
        _, vals, G = choices[q]
        t = time.perf_counter()
        stage = {'G_SS': vals.tolist()}
        try:
            core = CoreCover(C, G, S)
            stage.update(core_constraints=core.m, covers=len(core.covers))
            if core.covers:
                csp = PairCSP(core, gate, G)
                B, H = csp.solve(rng, max_candidates=max_candidates)
                stage.update(nodes=csp.nodes, candidates=csp.candidates,
                             partial_rejections=csp.partial_rejections, H_outcomes=csp.reasons)
                if B is not None:
                    assert gate.score(G, B, H) == 0
                    rec.update(matrices_json(G, B, H, C), hits=1, B_rank=rank(B, 3))
        except ValueError as e:
            stage['exhausted'] = str(e)
        stage['seconds'] = time.perf_counter()-t
        rec['phases'].append(stage)
        if rec.get('hits'):
            break
    rec.setdefault('hits', 0)
    rec['seconds'] = time.perf_counter()-start
    return rec
