"""Exact integer tangent Jacobian of the AME cut equations at a flat phase state.

Adapted from the research code without change of logic.

C and B are fixed; the binary amplitude vector alpha (length 2^N) is arbitrary
complex.  Coordinates delta alpha_x = alpha_x (r_x + i sqrt(3) s_x).  Real rows
are scaled by 2^(N+1) and imaginary rows by 2^(N+1)/sqrt(3), which makes the
Jacobian an integer matrix at sixth-root flat points.  The explicit trivial
(local-unitary) directions T satisfy J T = 0 exactly.  The rank of the integer
Gram matrix J^T J modulo a prime is a lower bound on its real rank, so
  nullity <= 2^(N+1) - rank_p(J^T J),   nullity >= rank_p(T).
Equality certifies the real nullity exactly.
"""
from __future__ import annotations

import itertools

import numpy as np
from scipy import sparse

from .algebra import PhaseGate, digits, rank, rref

H=np.array([2,1,-1,-2,-1,1],np.int64)
K=np.array([0,1,1,0,-1,-1],np.int64)


def modular_rank(a,p=101):
    a=np.array(a,dtype=np.int64,copy=True)%p;m,n=a.shape;r=0
    for c in range(n):
        choices=np.flatnonzero(a[r:,c])
        if not len(choices):continue
        j=r+choices[0];a[[r,j]]=a[[j,r]]
        a[r,c:]=a[r,c:]*pow(int(a[r,c]),-1,p)%p
        ids=np.arange(r+1,m);factors=a[ids,c].copy();ids=ids[factors!=0];factors=factors[factors!=0]
        if len(ids):a[ids,c:]=(a[ids,c:]-factors[:,None]*a[r,c:][None,:])%p
        r+=1
        if r==m:break
    return r


def setup(rec):
    G,B,Q,C=[np.array(rec[k],dtype=np.int64) for k in ('G','B','H','C')];N=len(G)
    X=digits(2,N);exp=(3*np.einsum('xi,ij,xj->x',X,np.triu(G,1),X)+2*np.einsum('xi,ij,xj->x',X,np.triu(Q,1),X))%6
    return N,G,B,Q,C,X,exp,PhaseGate(C,3)


def build_jacobian(rec):
    N,G,B,Q,C,X,exp,gate=setup(rec);m=2**N;k=N//2;nT=N-k
    u=digits(2,k);t=digits(2,nT);pw=2**np.arange(N-1,-1,-1)
    U,V=np.meshgrid(np.arange(2**k),np.arange(2**k),indexing='ij');U,V=U.ravel(),V.ravel();d=u[U]-u[V]
    ri=[];ci=[];data=[];row=0;metadata=[]
    for c,(A,T) in enumerate(zip(gate.cuts.A,gate.cuts.T)):
        rhs=d@B[np.ix_(A,T)]
        delta=-rhs@gate.L[c].T%3
        ok=np.all((delta@C[np.ix_(T,A)].T+rhs)%3==0,axis=1)
        full=np.zeros((2**k,2**nT,N),np.int64);full[:,:,A]=u[:,None,:];full[:,:,T]=t[None,:,:];ix=full@pw
        for e in np.flatnonzero(ok):
            iu,iv=ix[U[e]],ix[V[e]]
            phase=(exp[iu]-exp[iv]+2*(t@(B[np.ix_(T,A)]@delta[e])))%6
            h,kk=H[phase],K[phase]
            # Real row: h*(r_u+r_v)-3*k*(s_u-s_v).
            # Imag row: k*(r_u+r_v)+h*(s_u-s_v).
            for rr,cols,vals in ((row,np.r_[iu,iv,iu+m,iv+m],np.r_[h,h,-3*kk,3*kk]),
                                 (row+1,np.r_[iu,iv,iu+m,iv+m],np.r_[kk,kk,h,-h])):
                nonzero=vals!=0;ri.extend([rr]*int(nonzero.sum()));ci.extend(cols[nonzero].tolist());data.extend(vals[nonzero].tolist())
            metadata.append((c,int(U[e]),int(V[e]),delta[e].tolist()));row+=2
    J=sparse.coo_matrix((np.array(data,np.int64),(ri,ci)),shape=(row,2*m)).tocsr();J.sum_duplicates();J.eliminate_zeros()
    return J,metadata


def trivial_directions(rec):
    N,G,B,Q,C,X,exp,gate=setup(rec);m=2**N;cols=[];names=[]
    # Global phase and all nine local binary diagonal phases.
    for name,v in [('global',np.ones(m,np.int64))]+[(f'Z_{i}',1-2*X[:,i]) for i in range(N)]:
        cols.append(np.r_[np.zeros(m,np.int64),v]);names.append(name)
    free=np.flatnonzero(~B.any(axis=1));coupled=np.flatnonzero(B.any(axis=1));gauge_ranks=[]
    for i in coupled:
        e=np.eye(N,dtype=np.int64)[i];gauge_ranks.append(rank(np.array([e,C[i],B[i]]),3))
    for i in free:
        flip=np.arange(m)^(1<<(N-1-i));phase=(exp[flip]-exp)%6;h,kk=H[phase],K[phase]
        cols.append(np.r_[-3*kk,h]);names.append(f'X_{i}')
        z=1-2*X[:,i];cols.append(np.r_[z*h,z*kk]);names.append(f'Y_{i}')
    return np.stack(cols,axis=1),names,dict(free_binary_sites=free.tolist(),coupled_sites=coupled.tolist(),coupled_row_gauge_ranks=gauge_ranks)


def modular_rank_blocked(a, p=1009, panel=64):
    """Exact rank of an integer matrix modulo a prime p < 2^20, blocked.

    Same value as modular_rank (cross-checked in checks/tangent_screen.py),
    about 20x faster on 1024 x 1024 Gram matrices.  Columns are processed in
    panels: the independent rows of the current panel are found by an exact
    F_p row reduction, every other row is reduced by those pivot rows using
    multipliers lam = x_P inv(U_P), and the trailing columns are updated by one
    float64 matrix product.  Entries stay in [0, p), the inner dimension is at
    most `panel`, so every product sum is below panel * p^2 < 2^53: exact.
    """
    assert p < 2 ** 20 and panel * (p - 1) ** 2 < 2 ** 53
    a = np.array(a, dtype=np.int64, copy=True) % p
    rows, n = a.shape
    active = np.arange(rows)
    total = 0
    for c in range(0, n, panel):
        if not len(active):
            break
        cols = slice(c, min(c + panel, n))
        P = a[np.ix_(active, np.arange(n)[cols])]
        _, piv = rref(P.T, p)                 # pivot columns of P^T = independent rows of P
        k = len(piv)
        if k == 0:
            continue
        total += k
        piv_rows = active[piv]
        others = np.setdiff1d(active, piv_rows, assume_unique=True)
        if len(others):
            U = P[piv]                         # k x panel, rank k
            _, pc = rref(U, p)                 # k independent columns of U
            Uk = U[:, pc]
            inv, chk = rref(np.c_[Uk, np.eye(k, dtype=np.int64)], p)
            assert chk[:k] == list(range(k))
            inv = inv[:, k:]
            X = a[np.ix_(others, np.arange(n)[cols][pc])]
            lam = (X.astype(np.float64) @ inv.astype(np.float64)) % p      # others x k
            lam = lam.astype(np.int64)
            tail = np.arange(c, n)
            upd = (lam.astype(np.float64) @ a[np.ix_(piv_rows, tail)].astype(np.float64)) % p
            a[np.ix_(others, tail)] = (a[np.ix_(others, tail)] - upd.astype(np.int64)) % p
            # rows of the panel outside the pivot span are now zero on the whole panel
            assert not a[np.ix_(others, np.arange(n)[cols])].any()
        active = others
    return total


def gram_rank(J, primes=(1009, 10007)):
    """Largest modular rank of J^T J over the given primes (each a lower bound)."""
    gram = (J.T @ J).toarray()
    return max(modular_rank_blocked(gram, p) for p in primes)


def ising_direction(N, i, j):
    """Tangent column of exp(i t Z_i Z_j): r = 0, s = (-1)^(x_i + x_j)."""
    X = digits(2, N)
    m = 2 ** N
    return np.r_[np.zeros(m, np.int64), (1 - 2 * X[:, i]) * (1 - 2 * X[:, j])]


def screen(rec, primes=(1009, 10007)):
    """Free-direction screen: certified nullity and its explanation by Ising phases.

    The first prime is tried alone; the second only if the bound is not tight.
    """
    N = len(rec['G'])
    nvar = 2 * 2 ** N
    J, _ = build_jacobian(rec)
    T, names, info = trivial_directions(rec)
    assert not (J @ T).any()
    gram = (J.T @ J).toarray()
    tr = modular_rank(T, primes[0])
    rk = modular_rank_blocked(gram, primes[0])
    used = [primes[0]]
    for p in primes[1:]:
        if nvar - rk == tr:
            break
        rk = max(rk, modular_rank_blocked(gram, p))
        tr = max(tr, modular_rank(T, p))
        used.append(p)
    nul = nvar - rk
    out = dict(rank_lower_bound=rk, trivial_rank=tr, nullity_upper=nul, excess_upper=nul - tr,
               primes=used, free_sites=info['free_binary_sites'], coupled_sites=info['coupled_sites'])
    if nul == tr:
        out.update(excess_exact=0, ising_pairs=[], explained=True)
        return out
    ising = [(i, j) for i, j in itertools.combinations(range(N), 2)
             if not (J @ ising_direction(N, i, j)).any()]
    cols = [T] + [ising_direction(N, i, j)[:, None] for i, j in ising]
    app = np.concatenate(cols, axis=1)
    ar = max(modular_rank(app, p) for p in primes)
    out.update(ising_pairs=[list(p) for p in ising], appended_rank=ar,
               excess_exact=(ar - tr) if ar == nul else None, explained=(ar == nul))
    return out
