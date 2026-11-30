"""Dense, floating-point checks on full state vectors (independent of the
finite-field certificate: these build physical reduced density matrices).

Memory at N = 9: the state is 161 MB; one cut transposes it into a second
161 MB buffer; the realignment Gram accumulator is 36 x 36.
"""
from __future__ import annotations

import itertools

import numpy as np
from scipy.linalg import blas


def balanced_cuts(N):
    return list(itertools.combinations(range(N), N // 2))


def cut_error(psi, N, A, d=6):
    """Frobenius norm || rho_A - I/d^|A| || for the pure state psi (flat vector)."""
    A = list(A)
    rest = [i for i in range(N) if i not in A]
    dA = d ** len(A)
    # Fortran-ordered (dA, dRest) matrix without an extra copy beyond the transpose.
    M = np.asfortranarray(np.transpose(psi.reshape((d,) * N), A + rest).reshape(dA, -1))
    rho = blas.zherk(1.0, M)          # upper triangle of M M^dagger
    del M
    rho = np.triu(rho)
    diag = np.real(np.diag(rho)) - 1.0 / dA
    off = rho - np.diag(np.diag(rho))
    return float(np.sqrt(np.sum(diag ** 2) + 2 * np.sum(np.abs(off) ** 2)))


def all_cut_errors(psi, N, cuts=None):
    cuts = balanced_cuts(N) if cuts is None else cuts
    return [cut_error(psi, N, A) for A in cuts]


def realignment_J(psi, N, a, B, E, d=6, chunk=48):
    """J(a|B|E) = d^(2|E|) Tr[(R R^dagger)^2], R the realignment of rho_{aB}.

    G_R[(a,a'),(c,c')] = sum_{e,f} T[a,e,c,f] conj(T[a',e,c',f]),
    T[a,e,c,f] = sum_b P[a,b,e] conj(P[c,b,f]),  accumulated in chunks of e.
    """
    B, E = list(B), list(E)
    dB, dE = d ** len(B), d ** len(E)
    P = np.ascontiguousarray(np.transpose(psi.reshape((d,) * N), [a] + B + E)).reshape(d, dB, dE)
    Pc = P.conj()
    Gp = np.zeros((d * d, d * d), dtype=np.complex128)
    for e0 in range(0, dE, chunk):
        T = np.tensordot(P[:, :, e0:e0 + chunk], Pc, axes=([1], [1]))     # (a, e, c, f)
        T = np.transpose(T, (0, 2, 1, 3)).reshape(d * d, -1)               # rows (a, c)
        Gp += T @ T.conj().T                                                # [(a,c),(a',c')]
    del P, Pc
    GR = Gp.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d * d, d * d)
    return float(np.trace(GR @ GR).real) * d ** (2 * len(E))


def random_local_unitaries(psi, N, rng, d=6):
    """Apply independent QR-Haar U(d) on every site (returns a new vector)."""
    psi = psi.reshape((d,) * N)
    for i in range(N):
        q, r = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))
        q = q * (np.diag(r) / abs(np.diag(r))).conj()[None, :]
        psi = np.moveaxis(np.tensordot(q, psi, axes=(1, i)), 0, i)
    return np.ascontiguousarray(psi).reshape(-1)
