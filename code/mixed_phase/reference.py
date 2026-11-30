"""External reference states.  Neither is redistributed by this repository.

Kitamura AME(9,6): github.com/KitaKen1/ame-9-6-lean, file lean/AME96/Data.lean
at commit 500ee827dffbeed9bb2ed502adcd6690943a7463.  Run
  python data/reference/fetch_kitamura.py
to download it into data/reference/kitamura/ (gitignored) with SHA256 check.
Checks that need it report NOT RUN when it is absent.

Shi-Zhang-Zhao-Li AME(7,6): rebuilt from its published formula as written in
Hontarenko-Zyczkowski, arXiv:2610.17170v1, App. D, Eqs. (71)-(73): a two-branch
Steane-coset state with ternary graph Gamma = complement of the 7-cycle.
"""
from __future__ import annotations

import hashlib
import itertools
import re

import numpy as np

from ._paths import KITAMURA_LEAN

KITAMURA = dict(
    repository='https://github.com/KitaKen1/ame-9-6-lean',
    commit='500ee827dffbeed9bb2ed502adcd6690943a7463',
    path='lean/AME96/Data.lean',
    sha256='4306ade27cfe3464d086793dab96eb24814e5eef6173d1ec93eb94cc47a1719d',
)
KITAMURA['url'] = ('https://raw.githubusercontent.com/KitaKen1/ame-9-6-lean/'
                   f"{KITAMURA['commit']}/{KITAMURA['path']}")


class ReferenceMissing(RuntimeError):
    """Raised when an external reference is not available locally."""


def parse_lean(text):
    """Parse the four `def X : Matrix (Fin 9) (Fin 9) (ZMod p) := ![![...]]` blocks."""
    out = {}
    for name in ('G', 'B', 'H', 'C'):
        m = re.search(r'def\s+%s\s*:\s*Matrix\s*\(Fin\s+(\d+)\)\s*\(Fin\s+\d+\)\s*\(ZMod\s+(\d+)\)\s*:=\s*'
                      r'!\[(.*?)\]\s*\n\s*\n' % name, text, re.S)
        if not m:
            raise ValueError(f'matrix {name} not found in Data.lean')
        n, p = int(m.group(1)), int(m.group(2))
        rows = re.findall(r'!\[([^\[\]]*)\]', m.group(3))
        mat = [[int(v) for v in row.split(',')] for row in rows]
        if len(mat) != n or any(len(r) != n for r in mat) or any(not 0 <= v < p for r in mat for v in r):
            raise ValueError(f'malformed matrix {name}')
        out[name] = mat
    return out


def kitamura_record(path=KITAMURA_LEAN):
    """Kitamura's (G, B, H, C) as a record, after verifying the pinned SHA256."""
    if not path.exists():
        raise ReferenceMissing(f'{path.name} absent; run data/reference/fetch_kitamura.py')
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != KITAMURA['sha256']:
        raise ReferenceMissing(f'Data.lean SHA256 mismatch: {digest}')
    rec = parse_lean(raw.decode())
    G = np.array(rec['G'])
    B = np.array(rec['B'])
    S = sorted(set(np.flatnonzero(B.any(axis=1)).tolist()) |
               set(np.flatnonzero(np.array(rec['H']).any(axis=1)).tolist()))
    rec.update(id='kitamura', N=len(G), d=6, S=S, source=KITAMURA['url'])
    return rec


def kitamura_available():
    try:
        kitamura_record()
        return True
    except ReferenceMissing:
        return False


def shi_state():
    """Shi-Zhang-Zhao-Li AME(7,6), local label z = 3b + x (binary b, ternary x)."""
    N = 7
    w = np.exp(2j * np.pi / 3)
    XS = np.array(list(itertools.product([0, 1], repeat=N)), dtype=np.int64)
    YS = np.array(list(itertools.product([0, 1, 2], repeat=N)), dtype=np.int64)
    Hm = np.array([[1, 0, 1, 1, 1, 0, 0], [1, 1, 1, 0, 0, 1, 0], [0, 1, 1, 1, 0, 0, 1]])
    code = {tuple((np.array(m) @ Hm) % 2) for m in itertools.product([0, 1], repeat=3)}
    assert len(code) == 8
    Gam = np.array([[0 if (i - j) % 7 in (0, 1, 6) else 1 for j in range(7)] for i in range(7)])
    Q = np.einsum('ni,ij,nj->n', YS, np.triu(Gam, 1), YS) % 3
    c = np.array([1, 2, 1, 0, 0, 0, 0])
    G0, Gc = w ** Q, w ** ((Q + YS @ c) % 3)
    xidx = {tuple(x): n for n, x in enumerate(XS)}
    amp = np.zeros((2 ** N, 3 ** N), dtype=np.complex128)
    one = np.ones(7, dtype=np.int64)
    for b in code:
        amp[xidx[tuple(b)]] += G0
        amp[xidx[tuple((np.array(b) + one) % 2)]] += Gc
    powers = 6 ** np.arange(N - 1, -1, -1)
    psi = np.zeros(6 ** N, dtype=np.complex128)
    ybase = YS @ powers
    for n, x in enumerate(XS):
        psi[3 * (x @ powers) + ybase] = amp[n]
    return psi / np.linalg.norm(psi)
