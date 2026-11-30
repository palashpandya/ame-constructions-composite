"""Packaged state records and dense state vectors.

Record schema (one JSON object per line in data/ame_<N>_6.jsonl):
  id            "N9_s0507_i000": cell, construction seed, attempt index
  N, d, seed, index, S
  G, B, H, C    integer matrices (G over F2, B, H, C over F3); state below
  certificate   exact certificate fields, recomputed by checks/certificates.py
  construction  bookkeeping copied from the constructor output
  source        workspace-relative label of the original output file

Local basis label: z = 3*x + y on each site (x in {0,1}, y in {0,1,2}).
The constructor's engine used z = 3x + 4y mod 6; the two labels differ by a
fixed on-site permutation, so AME status and all LU invariants agree.
"""
from __future__ import annotations

import itertools
import json

import numpy as np

from ._paths import FAMILIES_FILE, STATE_FILES


def load_records(N=9, d=6):
    path = STATE_FILES[N, d]
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def by_id(records):
    return {r['id']: r for r in records}


def load_families():
    return json.loads(FAMILIES_FILE.read_text())['families']


def matrices(rec):
    return [np.array(rec[k], dtype=np.int64) for k in ('G', 'B', 'H', 'C')]


def digits(p, n):
    return np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int64)


def build_state(rec, dtype=np.complex128):
    """Dense flat phase state psi(x,y) = 6^(-N/2) (-1)^q_G(x) w^(q_C(y)+xBy+q_H(x)).

    Returned as a flat vector in the order of z_0 ... z_{N-1}, z = 3x + y.
    Memory: 16 * 6^N bytes (161 MB at N = 9); built one binary row at a time.
    """
    G, B, H, C = matrices(rec)
    N = len(G)
    X, Y = digits(2, N), digits(3, N)
    powers = 6 ** np.arange(N - 1, -1, -1)
    qC = np.einsum('yi,ij,yj->y', Y, np.triu(C, 1), Y) % 3
    roots = np.exp(2j * np.pi * np.arange(3) / 3) / np.sqrt(6.0 ** N)
    ybase = Y @ powers
    psi = np.empty(6 ** N, dtype=dtype)
    for x in X:
        phase = (qC + Y @ (x @ B) + x @ np.triu(H, 1) @ x) % 3
        sign = -1.0 if int(x @ np.triu(G, 1) @ x) % 2 else 1.0
        psi[3 * (x @ powers) + ybase] = sign * roots[phase]
    return psi


def apply_ising_phase(psi, N, i, j, t):
    """In-place exp(i t Z_i Z_j) psi with Z = (-1)^x on the binary digit of z = 3x+y."""
    z = np.array([1, 1, 1, -1, -1, -1], dtype=np.float64)
    phase = np.exp(1j * t * np.outer(z, z))
    shape = [1] * N
    shape[i] = shape[j] = 6
    view = psi.reshape((6,) * N)
    view *= phase.reshape(shape)
    return psi
