"""Full-state linearized AME equations using ternary sectors and binary symmetries.

The operator acts on arbitrary perturbations, with independent conjugate columns.
A sector Gram over Q(omega) specializes at a split prime to give an upper bound
on its nullity. The zero sector contributes once and other sectors in pairs.
"""
import itertools, json, sys, os
import numpy as np

from pathlib import Path
REPO = str(Path(__file__).resolve().parents[2])
sys.path.insert(0, f'{REPO}/code')
W = np.exp(2j * np.pi / 3)
PRIME = 1000003


def cube_root_mod(p):
    for g in range(2, 100):
        r = pow(g, (p - 1) // 3, p)
        if r != 1:
            return r


R3 = cube_root_mod(PRIME)
WV = np.array([1, R3, R3 * R3 % PRIME], dtype=np.int64)


def load_record(name):
    if name == 'kitamura':
        from mixed_phase.reference import kitamura_record
        return kitamura_record()                      # SHA256-checked inside; matrices never written out
    if name.startswith('N9_'):
        for line in open(f'{REPO}/data/ame_9_6.jsonl'):
            r = json.loads(line)
            if r['id'] == name:
                return r
        raise KeyError(name)
    for filename in ['ame_7_6.jsonl', 'ame_7_6_remaining.jsonl']:
        for line in open(f'{REPO}/data/{filename}'):
            record = json.loads(line)
            if record['id'] == name:
                return record
    raise KeyError(name)



class State:
    def __init__(self, name):
        rec = load_record(name)
        G, B, H, C = (np.array(rec[k], dtype=np.int64) for k in 'GBHC')
        self.name = name
        self.N = N = len(G)
        self.nA = (N - 1) // 2; self.nT = N - self.nA
        self.B, self.C = B % 3, C % 3
        self.XS = np.array(list(itertools.product([0, 1], repeat=N)), dtype=np.int64)
        self.P2 = 2 ** np.arange(N - 1, -1, -1); self.P3 = 3 ** np.arange(N - 1, -1, -1)
        self.nx = 2 ** N
        qG = np.einsum('ni,ij,nj->n', self.XS, np.triu(G, 1), self.XS) % 2
        self.aexp = np.einsum('ni,ij,nj->n', self.XS, np.triu(H, 1), self.XS) % 3
        self.sgn = 1 - 2 * qG
        self.lam = (self.XS @ B) % 3
        self.lamidx = self.lam @ self.P3
        self.c0 = 6.0 ** (-N / 2)
        self.phase = self.sgn * W ** self.aexp
        self.alpha = self.c0 * self.phase
        cpl = set(np.flatnonzero(B.any(axis=1)).tolist()) | set(np.flatnonzero(H.any(axis=1) | H.any(axis=0)).tolist())
        self.S = sorted(cpl); self.free = [i for i in range(N) if i not in cpl]
        self.f = len(self.free); self.bs = 2 * 2 ** len(self.S)
        self.CUTS = list(itertools.combinations(range(N), self.nA))
        self.YA = np.array(list(itertools.product(range(3), repeat=self.nA)), dtype=np.int64)
        self.XA = np.array(list(itertools.product(range(2), repeat=self.nA)), dtype=np.int64)
        self.XT = np.array(list(itertools.product(range(2), repeat=self.nT)), dtype=np.int64)
        self.PA3 = 3 ** np.arange(self.nA - 1, -1, -1); self.PT3 = 3 ** np.arange(self.nT - 1, -1, -1)
        self.reps = [k for k in range(3 ** N) if k <= self.neg(k)]
        self.cuts = None
        # scale: true G_k = scale * G_reduced   (all-p multiplicity times squared entry prefactor)
        self.scale = 3.0 ** self.nA * (3.0 ** (-N / 2) * 3.0 ** self.nT * self.c0) ** 2

    def kvec(self, k):
        return np.array([(k // int(p)) % 3 for p in self.P3], dtype=np.int64)

    def neg(self, k):
        return int(((-self.kvec(k)) % 3) @ self.P3)

    def prep(self):
        if self.cuts is not None:
            return
        self.cuts = []
        nu, nt = 2 ** self.nA, 2 ** self.nT
        for A in self.CUTS:
            A = list(A); T = [i for i in range(self.N) if i not in A]
            CTA = self.C[np.ix_(T, A)]
            img = ((self.YA @ CTA.T) % 3) @ self.PT3
            assert len(set(img.tolist())) == 3 ** self.nA, 'C_TA not injective'
            dlook = -np.ones(3 ** self.nT, dtype=np.int64); dlook[img] = np.arange(3 ** self.nA)
            QA = np.einsum('ni,ij,nj->n', self.YA, np.triu(self.C[np.ix_(A, A)], 1), self.YA) % 3
            xidx = np.zeros((nu, nt), dtype=np.int64)
            for ui, u in enumerate(self.XA):
                x = np.zeros((nt, self.N), dtype=np.int64); x[:, A] = u; x[:, T] = self.XT
                xidx[ui] = x @ self.P2
            dBT = (self.XA[None, :, :] - self.XA[:, None, :]) @ self.B[np.ix_(A, T)]      # [u,v,:] = (v-u) B_AT
            lamA = self.lam[xidx][:, :, A]                                                 # (nu, nt, nA)
            self.cuts.append(dict(A=A, T=T, dlook=dlook, QA=QA, xidx=xidx, dBT=dBT % 3, lamA=lamA))

    # ---- reduced matrix pieces for block k, one cut --------------------------------------------------------
    def cut_pieces(self, c, kv):
        """sign and exponent arrays, shape (nu, nu, nt):
           Ma[u,v,t] (column a_(u,t), row (u,v)),  Mb[u,v,t] (column b_(v,t), row (u,v)); ok[u,v]."""
        A, T = c['A'], c['T']
        rhs = (c['dBT'] - kv[T][None, None, :]) % 3
        d = c['dlook'][rhs @ self.PT3]                                  # (nu,nu) index of delta, -1 if none
        ok = d >= 0
        q = (-self.YA[np.maximum(d, 0)]) % 3                            # q = -delta
        qi = q @ self.PA3
        xi = c['xidx']
        base = (-c['QA'][qi])                                           # (nu,nu)
        lq = np.einsum('vtj,uvj->uvt', c['lamA'], q)                    # lam_A(v,t).q
        ea = (base[:, :, None] - lq - self.aexp[xi][None, :, :]) % 3
        sa = np.broadcast_to(self.sgn[xi][None, :, :], ea.shape)
        kq = q @ kv[A]
        eb = (self.aexp[xi][:, None, :] + base[:, :, None] - lq + kq[:, :, None]) % 3
        sb = np.broadcast_to(self.sgn[xi][:, None, :], eb.shape)
        return ok, sa, ea, sb, eb

    def gram(self, k, modp=False):
        """reduced Gram matrix of block k (size 2*nx).  modp: exact image in F_p (int64)."""
        self.prep()
        kv = self.kvec(k); nx = self.nx
        G = np.zeros((2 * nx, 2 * nx), dtype=np.int64 if modp else complex)
        for c in self.cuts:
            ok, sa, ea, sb, eb = self.cut_pieces(c, kv)
            if modp:
                Ma = (sa * WV[ea]) % PRIME * ok[:, :, None]; Mac = (sa * WV[(-ea) % 3]) % PRIME * ok[:, :, None]
                Mb = (sb * WV[eb]) % PRIME * ok[:, :, None]; Mbc = (sb * WV[(-eb) % 3]) % PRIME * ok[:, :, None]
            else:
                Ma = sa * W ** ea * ok[:, :, None]; Mac = Ma.conj()
                Mb = sb * W ** eb * ok[:, :, None]; Mbc = Mb.conj()
            xi = c['xidx']
            if modp:
                aa = np.einsum('uvt,uvs->uts', Mac, Ma) % PRIME
                bb = np.einsum('uvt,uvs->vts', Mbc, Mb) % PRIME
                ab = (Mac[:, :, :, None] * Mb[:, :, None, :]) % PRIME          # [u,v,t,s]
                ba = (Mbc[:, :, :, None] * Ma[:, :, None, :]) % PRIME          # [u,v,t(b col),s(a col)]
            else:
                aa = np.einsum('uvt,uvs->uts', Mac, Ma)
                bb = np.einsum('uvt,uvs->vts', Mbc, Mb)
                ab = Mac[:, :, :, None] * Mb[:, :, None, :]
                ba = Mbc[:, :, :, None] * Ma[:, :, None, :]
            G[xi[:, :, None], xi[:, None, :]] += aa
            G[nx + xi[:, :, None], nx + xi[:, None, :]] += bb
            G[xi[:, None, :, None], nx + xi[None, :, None, :]] += ab            # rows a_(u,t), cols b_(v,s)
            G[nx + xi[None, :, :, None], xi[:, None, None, :]] += ba            # rows b_(v,t), cols a_(u,s)
        return G % PRIME if modp else G

    # ---- binary (Walsh) block diagonalisation ---------------------------------------------------------------
    def walsh(self, G, modp=False):
        """G -> array [c, i, c', j] in the basis c' = T c: phase removed, Walsh on the free bits.
        i, j run over (part a/b, x_S).  Unnormalised (+-1) transform; float result divided by 2^f."""
        N, nx = self.N, self.nx
        if modp:
            d = (self.sgn * WV[self.aexp]) % PRIME; dc = (self.sgn * WV[(-self.aexp) % 3]) % PRIME
            D = np.concatenate([d, dc]); Dc = np.concatenate([dc, d])
            Gt = (Dc[:, None] * G % PRIME) * D[None, :] % PRIME
        else:
            D = np.concatenate([self.phase, self.phase.conj()])
            Gt = D.conj()[:, None] * G * D[None, :]
        Gt = Gt.reshape((2,) + (2,) * N + (2,) + (2,) * N)
        for off in (1, N + 2):
            for i in self.free:
                ax = off + i
                a0 = np.take(Gt, 0, axis=ax); a1 = np.take(Gt, 1, axis=ax)
                Gt = np.stack([a0 + a1, a0 - a1], axis=ax)
                if modp: Gt %= PRIME
        fr = [1 + i for i in self.free]; cp = [1 + i for i in self.S]
        perm = fr + [0] + cp + [N + 1 + a for a in fr] + [N + 1] + [N + 1 + a for a in cp]
        Gt = np.transpose(Gt, perm).reshape(2 ** self.f, self.bs, 2 ** self.f, self.bs)
        return Gt if modp else Gt / 2 ** self.f

    def unwalsh(self, cidx, V):
        """columns of V (bs, n) in sub-block c -> block coordinates (2 nx, n) (c = T c', normalised)."""
        N = self.N
        cb = np.array([(cidx >> (self.f - 1 - i)) & 1 for i in range(self.f)])
        ch = (1 - 2 * ((self.XS[:, self.free] @ cb) % 2)) / np.sqrt(2 ** self.f)         # (-1)^{c.x_F}
        xs = self.XS[:, self.S] @ (2 ** np.arange(len(self.S) - 1, -1, -1))
        h = self.bs // 2
        a = self.phase[:, None] * ch[:, None] * V[:h][xs]
        b = self.phase.conj()[:, None] * ch[:, None] * V[h:][xs]
        return np.concatenate([a, b], axis=0)

    # ---- dense objects ----------------------------------------------------------------------------------------
    def flat(self):
        N = self.N
        YS = np.array(list(itertools.product(range(3), repeat=N)), dtype=np.int64)
        return (3 * self.XS @ (6 ** np.arange(N - 1, -1, -1)))[:, None] + (YS @ (6 ** np.arange(N - 1, -1, -1)))[None, :], YS

    def tensor(self):
        FL, YS = self.flat()
        Q = np.einsum('ni,ij,nj->n', YS, np.triu(self.C, 1), YS) % 3
        psi = np.zeros(6 ** self.N, complex)
        for xi in range(self.nx):
            psi[FL[xi]] = self.alpha[xi] * W ** ((Q + YS @ self.lam[xi]) % 3)
        self._Q = Q; self._FL = FL
        return psi.reshape((6,) * self.N)

    def to_F(self, v):
        N = self.N
        amp = v.reshape(-1)[self._FL] * W ** (-self._Q)[None, :]
        return (np.fft.fftn(amp.reshape((self.nx,) + (3,) * N), axes=range(1, N + 1)) * 3 ** (-N / 2)).reshape(self.nx, -1)

    def from_F(self, F):
        N = self.N
        amp = np.fft.ifftn(F.reshape((self.nx,) + (3,) * N), axes=range(1, N + 1)).reshape(self.nx, -1) * 3 ** (N / 2)
        amp *= W ** self._Q[None, :]
        psi = np.zeros(6 ** N, complex); psi[self._FL.reshape(-1)] = amp.reshape(-1)
        return psi.reshape((6,) * N)

    def midx(self, k):
        return ((self.lam + self.kvec(k)[None, :]) % 3) @ self.P3

    def coords(self, F, k):
        x = np.arange(self.nx)
        return np.concatenate([F[..., x, self.midx(k)], np.conj(F[..., x, self.midx(self.neg(k))])], axis=-1)

    def F_from_block(self, k, a, b):
        F = np.zeros((self.nx, 3 ** self.N), complex)
        x = np.arange(self.nx)
        F[x, self.midx(k)] += a
        if k != self.neg(k):
            F[x, self.midx(self.neg(k))] += b
        return F

    # ---- LU tangent, sparse in sector coordinates -----------------------------------------------------------
    def lu_sectors(self):
        """dict: sector index k -> dense (316 or 246, nx) array of a_k(x) coefficients of the LU generators
        (i psi0; i h psi0 with h traceless Hermitian on one site).  Closed form for a matrix unit E_ab on site j:
           <b_{m,x}, E_ab psi0> = [x_j = xa] alpha(x') 3^{N/2-1} w^{lam(x')_j yb - m_j ya},
           m_i = lam(x')_i + (yb-ya) C_ji (i != j), m_j free;  x' = x with x_j -> xb."""
        N, nx = self.N, self.nx
        gens = [('phase', None)]
        hb = herm_basis()
        ngen = 1 + N * len(hb)
        out = {}

        def add(g, k, x, val):
            if k not in out:
                out[k] = np.zeros((ngen, nx), complex)
            np.add.at(out[k][g], x, val)
        add(0, 0, np.arange(nx), 1j * self.alpha * 3 ** (N / 2))
        g = 1
        ej = np.eye(N, dtype=np.int64)
        for j in range(N):
            # unit[a][b]: list of (k array, x array, val array)
            unit = {}
            for a in range(6):
                for b in range(6):
                    xa, ya, xb, yb = a // 3, a % 3, b // 3, b % 3
                    x = np.flatnonzero(self.XS[:, j] == xa)
                    xp = x + (xb - xa) * self.P2[j]
                    lamp = self.lam[xp]
                    ent = []
                    for mj in range(3):
                        m = (lamp + (yb - ya) * self.C[j][None, :]) % 3
                        m[:, j] = mj
                        ks = ((m - self.lam[x]) % 3) @ self.P3
                        val = self.alpha[xp] * 3 ** (N / 2 - 1) * W ** ((lamp[:, j] * yb - mj * ya) % 3)
                        ent.append((ks, x, val))
                    unit[a, b] = ent
            for h in hb:
                for a in range(6):
                    for b in range(6):
                        if h[a, b] == 0: continue
                        for ks, x, val in unit[a, b]:
                            for kk in np.unique(ks):
                                sel = ks == kk
                                add(g, int(kk), x[sel], 1j * h[a, b] * val[sel])
                g += 1
        return out


def herm_basis(d=6):
    out = []
    for a in range(d):
        for b in range(a + 1, d):
            E = np.zeros((d, d), complex); E[a, b] = E[b, a] = 1 / np.sqrt(2); out.append(E)
            E = np.zeros((d, d), complex); E[a, b] = -1j / np.sqrt(2); E[b, a] = 1j / np.sqrt(2); out.append(E)
    for k in range(1, d):
        D = np.zeros(d); D[:k] = 1; D[k] = -k; D /= np.linalg.norm(D); out.append(np.diag(D).astype(complex))
    return out


def lu_vectors(psi0):
    N = psi0.ndim
    yield 1j * psi0
    for j in range(N):
        for h in herm_basis():
            yield 1j * np.moveaxis(np.tensordot(h, psi0, axes=([1], [j])), 0, j)


def lu_block_coords(st, lus, k):
    """(ngen, 2 nx) coordinates c = (a_k, conj a_{-k}) of the LU generators in block k, or None"""
    kn = st.neg(k)
    if k not in lus and kn not in lus:
        return None
    ng = next(iter(lus.values())).shape[0]
    z = np.zeros((ng, st.nx), complex)
    return np.concatenate([lus.get(k, z), np.conj(lus.get(kn, z))], axis=1)


def batched_rank_mod(A, p=PRIME):
    """ranks of A[b] (nb, n, n) over F_p, Gauss-Jordan vectorised over the batch."""
    A = A.copy() % p
    nb, n, _ = A.shape
    used = np.zeros((nb, n), dtype=bool)
    bi = np.arange(nb)
    for c in range(n):
        cand = (A[:, :, c] != 0) & ~used
        has = cand.any(axis=1)
        if not has.any(): continue
        piv = cand.argmax(axis=1)
        pv = A[bi, piv, c]
        inv = np.array([pow(int(v), p - 2, p) if h else 0 for v, h in zip(pv, has)], dtype=np.int64)
        prow = A[bi, piv] * inv[:, None] % p                       # (nb, n), zero where no pivot
        col = A[:, :, c].copy()
        col[bi, piv] = 0
        A = (A - col[:, :, None] * prow[:, None, :]) % p
        hb = bi[has]
        A[hb, piv[has]] = prow[has]
        used[hb, piv[has]] = True
    return used.sum(axis=1)


def cut_perm(N, A):
    return list(A) + [i for i in range(N) if i not in A]


def dense_L_normsq(st, psi0, dpsi):
    dA = 6 ** st.nA
    tot = 0.0
    for A in st.CUTS:
        perm = cut_perm(st.N, A)
        M = np.ascontiguousarray(np.transpose(psi0, perm)).reshape(dA, -1)
        D = np.ascontiguousarray(np.transpose(dpsi, perm)).reshape(dA, -1)
        Pm = D @ M.conj().T
        tot += np.linalg.norm(Pm + Pm.conj().T) ** 2
    return tot


def lu_coords(psi0, v):
    """coordinates on the orthogonal LU generators; sum of squares = ||P_LU v||^2 (AME orthogonality)"""
    N = psi0.ndim
    HB = np.array(herm_basis())
    c = [np.imag(np.vdot(psi0, v))]
    for j in range(N):
        ax = [k for k in range(N) if k != j]
        M = np.tensordot(v, psi0.conj(), axes=(ax, ax))
        c.extend(np.sqrt(6) * np.imag(np.einsum('hab,ba->h', HB, M)))
    return np.array(c)


# Walsh-reduced Gram blocks assembled directly from the cut matrices.
def _walsh_setup(st):
    """pos[col]: position of block column col in the order (part, x_S, x_F); Hadamard matrix on the free bits
    with the same sub-block numbering as State.walsh / State.unwalsh."""
    if getattr(st, '_wpos', None) is not None:
        return
    nS, f = len(st.S), st.f
    xs = st.XS[:, st.S] @ (2 ** np.arange(nS - 1, -1, -1)) if nS else np.zeros(st.nx, dtype=np.int64)
    xf = st.XS[:, st.free] @ (2 ** np.arange(f - 1, -1, -1)) if f else np.zeros(st.nx, dtype=np.int64)
    p = xs * 2 ** f + xf
    st._wpos = np.concatenate([p, st.nx + p])
    bits = np.array(list(itertools.product([0, 1], repeat=f)), dtype=np.int64).reshape(2 ** f, f)
    st._wH = (1 - 2 * ((bits @ bits.T) % 2)).astype(np.float64)                  # [x_F, c]


def _walsh_cols(st, Mc, modp):
    """Mc (rows, 2 nx) with columns already in the order pos and scaled by the phase -> (2^f, rows, bs)."""
    r = Mc.shape[0]
    Mt = Mc.reshape(r, st.bs, 2 ** st.f)
    if modp:                                    # entries < 1e6, 2^f terms: exact in float64
        Mt = (Mt.astype(np.float64) @ st._wH).astype(np.int64) % PRIME
    else:
        Mt = Mt @ st._wH
    return np.ascontiguousarray(np.transpose(Mt, (2, 0, 1)))


def gram_w(st, k, modp=False, vecs=None, ustep=int(os.environ.get("FS9_USTEP", "2"))):
    """diagonal Walsh sub-blocks (2^f, bs, bs) of the reduced Gram matrix of block k; equal to the diagonal of
    st.walsh(st.gram(k, modp), modp).  vecs (n, 2 nx): also returns sum_rows |M c|^2 for each (float only).
    Rows are processed in chunks of ustep values of u so that the working set stays in cache.
    modp: all arithmetic in float64 on integers < 2^53 (entries < 1e6; sums of at most 2^f, resp. ustep*2^nA,
    products < 1e12), hence exact."""
    st.prep(); _walsh_setup(st)
    kv = st.kvec(k); nx = st.nx; nu = 2 ** st.nA
    nc = 2 ** st.f; pos = st._wpos; H = st._wH
    out = np.zeros((nc, st.bs, st.bs), dtype=np.float64 if modp else complex)
    quad = np.zeros(len(vecs)) if vecs is not None else None
    WVf = WV.astype(np.float64); W3 = W ** np.arange(3); ip = 1.0 / PRIME

    def fmod(x):                                 # x -> x mod p up to a multiple of p, |result| < 2p; exact integers
        return x - PRIME * np.floor(x * ip)
    if vecs is not None:                         # M v = (M D)(D^-1 v)
        D = np.concatenate([st.phase, st.phase.conj()])
        vp = np.zeros_like(vecs); vp[:, pos] = vecs * D.conj()[None, :]
        vpT = np.ascontiguousarray(vp.T)
    iu = np.arange(ustep)[:, None, None]; iv = np.arange(nu)[None, :, None]
    for c in st.cuts:
        ok, sa, ea, sb, eb = st.cut_pieces(c, kv)
        xi = c['xidx']
        pa = pos[xi]; pb = pos[nx + xi]
        # entries of M D (D = column phase): signs and exponents combine, no products needed
        ea = (ea + st.aexp[xi][:, None, :]) % 3; sa = sa * st.sgn[xi][:, None, :]
        eb = (eb - st.aexp[xi][None, :, :]) % 3; sb = sb * st.sgn[xi][None, :, :]
        acc = np.zeros_like(out)
        for u0 in range(0, nu, ustep):
            okf = np.flatnonzero(ok[u0:u0 + ustep].reshape(-1))
            if not len(okf): continue
            us = slice(u0, u0 + ustep)
            ia = pa[us][:, None, :]; ib = pb[None, :, :]
            r = len(okf)
            if modp:
                M = np.zeros((ustep, nu, 2 * nx)); Mc = np.zeros((ustep, nu, 2 * nx))
                M[iu, iv, ia] = sa[us] * WVf[ea[us]]; M[iu, iv, ib] = sb[us] * WVf[eb[us]]
                Mc[iu, iv, ia] = sa[us] * WVf[(-ea[us]) % 3]; Mc[iu, iv, ib] = sb[us] * WVf[(-eb[us]) % 3]
                Mt = fmod(M.reshape(ustep * nu, -1)[okf].reshape(r, st.bs, nc) @ H)
                Mtc = fmod(Mc.reshape(ustep * nu, -1)[okf].reshape(r, st.bs, nc) @ H)
                acc += np.matmul(np.transpose(Mtc, (2, 1, 0)), np.transpose(Mt, (2, 0, 1)))
            else:
                M = np.zeros((ustep, nu, 2 * nx), dtype=complex)
                M[iu, iv, ia] = sa[us] * W3[ea[us]]; M[iu, iv, ib] = sb[us] * W3[eb[us]]
                M = M.reshape(ustep * nu, -1)[okf]
                if vecs is not None:
                    quad += (np.abs(M @ vpT) ** 2).sum(axis=0)
                Mt = M.reshape(r, st.bs, nc) @ H
                acc += np.matmul(np.transpose(Mt.conj(), (2, 1, 0)), np.transpose(Mt, (2, 0, 1)))
        # modp bounds: |Mt| < 2p, products < 4e12, ustep*2^nA rows, 2^nA/ustep chunks: |acc| < 4e12 * 4^nA < 2^53
        out += fmod(acc) if modp else acc
    if modp:
        return np.mod(out, PRIME).astype(np.int64)
    return (out / nc, quad) if vecs is not None else out / nc
