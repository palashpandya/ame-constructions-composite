"""Exact realignment-purity invariant J of mixed phase states (phase replica).

Adapted from the research code without change of logic.

For a partition of the parties into A (one party), B and E (|B| = |E|), let
rho_AB = Tr_E |psi><psi| and R[(a,a'),(b,b')] = rho_AB[(a,b),(a',b')].  Then
  K = Tr[(R R^dagger)^2],   J = d^(2|E|) K   (d = 6).
J is invariant under arbitrary local U(6) on every party and under complex
conjugation; it is symmetric under B <-> E.  The mean of J over all unordered
partitions is also invariant under party permutations.

klein(record, colors) evaluates K as a four-copy Klein contraction with colors
3 on A, 1 on B, 0 on E.  Binary variables are summed by quadratic elimination,
ternary ones by Gauss sums; only 4|S| active binary bits are enumerated.  The
result is an exact Fraction: no floating point enters.
"""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from fractions import Fraction

import numpy as np

from .algebra import digits


def binary_sum(A,active):
    A=A.copy()%2;n=len(A);linear=np.zeros(n,dtype=np.int64);constant=0
    free=[i for i in range(n) if i not in active];pairs=0
    while True:
        edge=next(((i,j) for k,i in enumerate(free) for j in free[k+1:] if A[i,j]),None)
        if edge is None:break
        i,j=edge;free.remove(i);free.remove(j);pairs+=1
        L=A[i].copy();M=A[j].copy();L[[i,j]]=0;M[[i,j]]=0
        li,lj=linear[i],linear[j];constant^=int(li*lj)
        linear^=(li*M+lj*L+L*M)%2
        A^=(np.outer(L,M)+np.outer(M,L))%2
        A[[i,j],:]=0;A[:,[i,j]]=0;linear[[i,j]]=0
    return np.triu(A[np.ix_(active,active)],1),linear[active],constant,A[np.ix_(free,active)],linear[free],n-len(active)-pairs


def ternary_sum(A,M):
    A=A.copy()%3;M=M.copy()%3;n=len(A);Q=np.zeros((M.shape[1],M.shape[1]),np.int64);r=0;legendre=1
    while A.any():
        diag=np.flatnonzero(np.diag(A))
        if len(diag):i=int(diag[0])
        else:
            i,j=np.argwhere(np.triu(A,1)!=0)[0]
            # Old Y = U new Y, U[j,i]=1.
            U=np.eye(len(A),dtype=np.int64);U[j,i]=1
            A=U.T@A@U%3;M=U.T@M%3;i=int(i)
        d=int(A[i,i]);inv=pow(d,-1,3);v=A[:,i].copy();mi=M[i].copy()
        Q=(Q-pow(2*d%3,-1,3)*np.outer(mi,mi))%3
        legendre*=1 if (2*d)%3==1 else -1;r+=1
        A=(A-inv*np.outer(v,v))%3;M=(M-inv*v[:,None]*mi[None,:])%3
        A=np.delete(np.delete(A,i,axis=0),i,axis=1);M=np.delete(M,i,axis=0)
    return Q,M,r,legendre


def klein(record,colors):
    G,B,H,C=[np.array(record[k],dtype=np.int64) for k in ('G','B','H','C')];N=len(G);n=4*N
    HH=np.triu(H,1);S=np.flatnonzero(B.any(1)|HH.any(0)|HH.any(1)).tolist()
    active=[r*N+i for r in range(4) for i in S];lookup={v:i for i,v in enumerate(active)};m=len(active)
    A2=np.zeros((n,n),np.int64);A3=A2.copy();L=np.zeros((n,m),np.int64);QH=np.zeros((m,m),np.int64)
    for i in range(N):
        for j in range(i+1,N):
            for r in range(4):
                for sign,rr,ss in ((1,r,r),(-1,r^int(colors[i]),r^int(colors[j]))):
                    a,b=rr*N+i,ss*N+j
                    A2[a,b]=(A2[a,b]+G[i,j])%2;A2[b,a]=A2[a,b]
                    A3[a,b]+=sign*C[i,j];A3[b,a]+=sign*C[i,j]
                    if HH[i,j]:QH[lookup[a],lookup[b]]+=sign*HH[i,j]
    for i in S:
        for j in range(N):
            for r in range(4):
                L[r*N+j,lookup[r*N+i]]+=B[i,j]
                L[(r^int(colors[j]))*N+j,lookup[(r^int(colors[i]))*N+i]]-=B[i,j]
    Q2,l2,c2,E2,b2,pow2=binary_sum(A2,active)
    Q3,E3,rank3,legendre=ternary_sum(A3,L)
    X=digits(2,m)
    if len(E2):X=X[np.all((X@E2.T+b2)%2==0,axis=1)]
    if len(E3):X=X[np.all(X@E3.T%3==0,axis=1)]
    signs=1-2*((np.einsum('xi,ij,xj->x',X,Q2,X)+X@l2+c2)%2)
    phase=np.einsum('xi,ij,xj->x',X,(Q3+QH)%3,X)%3
    counts=[int(signs[phase==i].sum()) for i in range(3)]
    a2=2*counts[0]-counts[1]-counts[2];b2c=counts[1]-counts[2]
    sign=legendre*(-1)**(rank3//2)
    if rank3%2==0:
        assert b2c==0,(counts,rank3)
        value=Fraction(sign*(2**pow2)*(3**(n-rank3//2))*a2,2*6**(4*N))
    else:
        assert a2==0,(counts,rank3)
        value=Fraction(-sign*(2**pow2)*(3**(n-(rank3-1)//2))*b2c,2*6**(4*N))
    return value,dict(active=S,binary_power=pow2,ternary_rank=rank3,remaining_binary_rows=len(X),counts=counts)


def partitions(N):
    """Unordered partitions a | B | E with |B| = |E| = (N-1)/2 (B < E lexicographically)."""
    h = (N - 1) // 2
    for a in range(N):
        rest = [i for i in range(N) if i != a]
        for B in itertools.combinations(rest, h):
            E = tuple(i for i in rest if i not in B)
            if B < E:
                yield a, B, E


def colors_for(N, a, B):
    colors = [0] * N
    colors[a] = 3
    for b in B:
        colors[b] = 1
    return colors


def J_exact(record, a, B):
    N = len(record['G'])
    K, _ = klein(record, colors_for(N, a, B))
    return K * 6 ** (N - 1)


def fingerprint(record):
    """All exact J values over the unordered partitions, their histogram and mean."""
    N = len(record['G'])
    rows = []
    for a, B, E in partitions(N):
        rows.append(dict(A=a, B=list(B), E=list(E), J=str(J_exact(record, a, B))))
    hist = Counter(r['J'] for r in rows)
    histogram = sorted(hist.items(), key=lambda z: Fraction(z[0]))
    mean = sum(Fraction(r['J']) for r in rows) / len(rows)
    return dict(partitions=len(rows), mean_J=str(mean), distinct_values=len(hist),
                histogram=[[j, n] for j, n in histogram],
                histogram_sha256=hashlib.sha256(json.dumps(histogram).encode()).hexdigest(),
                values=rows)
