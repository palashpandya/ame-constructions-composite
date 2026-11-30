"""Structured assembly of the Walsh sub-blocks (fs9.gram_w gives the same matrices, 10-20x slower).

For a cut (A,T), row (u,v) of the reduced block matrix M D (D = column phase) has entries
    Va[u,v,t] in column a_(u,t),   Vb[u,v,t] in column b_(v,t),      t in {0,1}^T.
Free subsystems F = F_A + F_T, coupled sites S = S_A + S_T.  In the Walsh basis on the free bits (sub-block c = (c_A,c_T),
column (part, x_S)) the row becomes
    a-part:  chi_{c_A}(u_FA) * At[u,v,c_T,t_S]   at x_S = (u_SA, t_S),      At = Walsh over t_FT of Va
    b-part:  chi_{c_A}(v_FA) * Bt[u,v,c_T,t_S]   at x_S = (v_SA, t_S).
Hence, per cut, the diagonal sub-block (c,c) of the Gram matrix is
    aa[(uS,tS),(uS,tS')] = sum_{uF,v} conj(At) At'                 (independent of c_A)
    bb[(vS,tS),(vS,tS')] = sum_{u,vF} conj(Bt) Bt'                 (independent of c_A)
    ab[(uS,tS),(vS,tS')] = sum_{uF,vF} chi_{c_A}(uF+vF) conj(At) Bt',    ba = ab^dagger.
Nothing here assumes that the off-diagonal sub-blocks (c != c') vanish.  That is tested separately on EVERY block:
with a random vector z, G z is computed from the rows directly (all sub-blocks coupled) and compared with the
block-diagonal product sum_c G_cc z_c, mod p (exact; a nonzero off-diagonal part escapes with probability <= 1/p
per block) and in floating point.

modp: float64 arithmetic on exact integers.  fmod leaves |x| < 2p, products < 4e12, every sum has at most 256
terms before the next fmod: < 2^53."""
import itertools, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fs9
W = fs9.W


def _bits(n):
    return np.array(list(itertools.product([0, 1], repeat=n)), dtype=np.int64).reshape(2 ** n, n)


def prep_b(st):
    if getattr(st, '_bcuts', None) is not None:
        return
    st.prep()
    N, nA, nT = st.N, st.nA, st.nT
    f, nS = st.f, len(st.S)
    st._bcuts = []
    for c in st.cuts:
        A, T = c['A'], c['T']
        FA = [i for i in A if i in st.free]; SA = [i for i in A if i in st.S]
        FT = [i for i in T if i in st.free]; ST = [i for i in T if i in st.S]
        fA, sA, fT, sT = len(FA), len(SA), len(FT), len(ST)
        uS = [A.index(i) for i in SA]; uF = [A.index(i) for i in FA]
        tF = [T.index(i) for i in FT]; tS = [T.index(i) for i in ST]
        perm = uS + uF + [nA + a for a in uS] + [nA + a for a in uF] + [2 * nA + a for a in tF] + [2 * nA + a for a in tS]
        wf = lambda L: np.array([2 ** (f - 1 - st.free.index(i)) for i in L], dtype=np.int64)
        ws = lambda L: np.array([2 ** (nS - 1 - st.S.index(i)) for i in L], dtype=np.int64)
        cidx = (_bits(fA) @ wf(FA))[:, None] + (_bits(fT) @ wf(FT))[None, :]            # [cA, cT] -> c
        sidx = (_bits(sA) @ ws(SA))[:, None] + (_bits(sT) @ ws(ST))[None, :]            # [uS, tS] -> x_S
        Hf = (1 - 2 * ((_bits(fA) @ _bits(fA).T) % 2)).astype(np.float64)               # [cA, uF]
        Xc = (Hf[:, :, None] * Hf[:, None, :]).reshape(2 ** fA, -1)                      # [cA, (uF,vF)]
        st._bcuts.append(dict(perm=perm, tFax=[2 * nA + a for a in tF], dims=(2 ** sA, 2 ** fA, 2 ** sA, 2 ** fA, 2 ** fT, 2 ** sT),
                              cidx=cidx, sidx=sidx, Hf=Hf, Xc=Xc))


def _wt(V, bc, nA, nT):
    """V[u,v,t] -> [uS,uF,vS,vF,cT,tS] (Walsh over the free bits of t)."""
    X = V.reshape((2,) * (2 * nA + nT))
    for ax in bc['tFax']:
        a0 = np.take(X, 0, axis=ax); a1 = np.take(X, 1, axis=ax)
        X = np.stack([a0 + a1, a0 - a1], axis=ax)
    return np.ascontiguousarray(np.transpose(X, bc['perm'])).reshape(bc['dims'])


def gram_s(st, k, modp=False, vecs=None, z=None):
    """Returns (diag, quad, gz):
    diag (2^f, bs, bs): diagonal Walsh sub-blocks of the reduced Gram matrix of block k (float: normalised as
          fs9.gram_w; modp: int64, unnormalised transform, identical to fs9.gram_w(modp=True)).
    quad: sum_rows |M v|^2 for each row of vecs (n, 2 nx), float only.
    gz:   (2^f, bs) full product G z, computed from the rows with all sub-blocks coupled, for z (2^f, bs)."""
    prep_b(st)
    P = fs9.PRIME; ip = 1.0 / P
    kv = st.kvec(k); nx = st.nx; nA, nT = st.nA, st.nT
    nc = 2 ** st.f; h = st.bs // 2
    WVf = fs9.WV.astype(np.float64); W3 = W ** np.arange(3)
    fm = (lambda x: x - P * np.floor(x * ip)) if modp else (lambda x: x)
    cj = (lambda x: x) if modp else np.conj                      # modp: conjugates are carried as separate arrays
    out = np.zeros((nc, st.bs, st.bs), dtype=np.float64 if modp else complex)
    gz = None
    if z is not None:
        zf = z.astype(np.float64) if modp else z
        gz = np.zeros((nc, st.bs), dtype=np.float64 if modp else complex)
    quad = None
    if vecs is not None:
        D = np.concatenate([st.phase, st.phase.conj()])
        vd = vecs * D.conj()[None, :]
        quad = np.zeros(len(vecs))
    for c, bc in zip(st.cuts, st._bcuts):
        ok, sa, ea, sb, eb = st.cut_pieces(c, kv)
        xi = c['xidx']
        ea = (ea + st.aexp[xi][:, None, :]) % 3; sa = sa * st.sgn[xi][:, None, :] * ok[:, :, None]
        eb = (eb - st.aexp[xi][None, :, :]) % 3; sb = sb * st.sgn[xi][None, :, :] * ok[:, :, None]
        if modp:
            At = fm(_wt(sa * WVf[ea], bc, nA, nT)); Bt = fm(_wt(sb * WVf[eb], bc, nA, nT))
            Ac = fm(_wt(sa * WVf[(-ea) % 3], bc, nA, nT)); Bc = fm(_wt(sb * WVf[(-eb) % 3], bc, nA, nT))
        else:
            Va = sa * W3[ea]; Vb = sb * W3[eb]
            if vecs is not None:
                mv = np.einsum('uvt,nut->nuv', Va, vd[:, xi]) + np.einsum('uvt,nvt->nuv', Vb, vd[:, nx + xi])
                quad += (np.abs(mv) ** 2).sum(axis=(1, 2))
            At = _wt(Va, bc, nA, nT); Bt = _wt(Vb, bc, nA, nT); Ac = At.conj(); Bc = Bt.conj()
        dS, dF, _, _, dcT, dtS = bc['dims']
        cidx, sidx, Xc, Hf = bc['cidx'], bc['sidx'], bc['Xc'], bc['Hf']
        # aa: [uS, cT, (uF,vS,vF), tS]
        X = np.transpose(At, (0, 4, 1, 2, 3, 5)).reshape(dS, dcT, -1, dtS)
        Xh = np.transpose(Ac, (0, 4, 1, 2, 3, 5)).reshape(dS, dcT, -1, dtS)
        aa = fm(np.matmul(np.transpose(Xh, (0, 1, 3, 2)), X))                         # [uS, cT, tS, tS']
        out[cidx[:, None, :, None, None], sidx[None, :, None, :, None], sidx[None, :, None, None, :]] += aa[None]
        # bb: [vS, cT, (uS,uF,vF), tS]
        Y = np.transpose(Bt, (2, 4, 0, 1, 3, 5)).reshape(dS, dcT, -1, dtS)
        Yh = np.transpose(Bc, (2, 4, 0, 1, 3, 5)).reshape(dS, dcT, -1, dtS)
        bb = fm(np.matmul(np.transpose(Yh, (0, 1, 3, 2)), Y))
        out[cidx[:, None, :, None, None], h + sidx[None, :, None, :, None], h + sidx[None, :, None, None, :]] += bb[None]
        # ab, ba: product [uS,uF,vS,vF,cT,tS,tS'] -> [(uF,vF), uS, vS, cT, tS, tS'] -> Walsh on the diagonal frequency
        sh = (-1, dS, dS, dcT, dtS, dtS)
        Pab = np.transpose(Ac[..., :, None] * Bt[..., None, :], (1, 3, 0, 2, 4, 5, 6)).reshape(dF * dF, -1)
        ab = fm(Xc @ fm(Pab)).reshape(sh)                                             # [cA, uS, vS, cT, tS, tS']
        I = cidx[:, None, None, :, None, None]
        Ja = sidx[None, :, None, None, :, None]; Jb = h + sidx[None, None, :, None, None, :]
        out[I, Ja, Jb] += ab
        if modp:
            Pba = np.transpose(At[..., :, None] * Bc[..., None, :], (1, 3, 0, 2, 4, 5, 6)).reshape(dF * dF, -1)
            out[I, Jb, Ja] += fm(Xc @ fm(Pba)).reshape(sh)
        else:
            out[I, Jb, Ja] += ab.conj()
        if z is not None:
            # row products y[uS,uF,vS,vF] = (row of M~) . z, all sub-blocks together
            Za = zf[cidx[:, None, :, None], sidx[None, :, None, :]]                   # [cA, uS, cT, tS]
            Zb = zf[cidx[:, None, :, None], h + sidx[None, :, None, :]]
            Zat = fm(np.tensordot(Hf.T, Za, axes=(1, 0)))                             # [uF, uS, cT, tS]
            Zbt = fm(np.tensordot(Hf.T, Zb, axes=(1, 0)))                             # [vF, vS, cT, tS]
            y = fm(np.einsum('aubvTs,uaTs->aubv', At, Zat)) + fm(np.einsum('aubvTs,vbTs->aubv', Bt, Zbt))
            y = fm(y)
            ra = fm(np.einsum('aubvTs,aubv->uaTs', Ac, y))                            # [uF, uS, cT, tS]
            rb = fm(np.einsum('aubvTs,aubv->vbTs', Bc, y))
            ra = fm(np.tensordot(Hf, ra, axes=(1, 0))); rb = fm(np.tensordot(Hf, rb, axes=(1, 0)))   # [cA, ., cT, tS]
            gz[cidx[:, None, :, None], sidx[None, :, None, :]] += ra
            gz[cidx[:, None, :, None], h + sidx[None, :, None, :]] += rb
    if modp:
        out = np.mod(out, P).astype(np.int64)
        if gz is not None: gz = np.mod(gz, P).astype(np.int64)
    else:
        out = out / nc
        if gz is not None: gz = gz / nc
    return out, quad, gz


def offdiag_test(st, k, diag_f, diag_p, rng):
    """Random-vector test that the Walsh-transformed Gram matrix of block k is block diagonal with the assembled
    diagonal blocks.  Returns (exact_ok mod p, float relative residual)."""
    nc, bs = 2 ** st.f, st.bs
    P = fs9.PRIME
    z = rng.integers(0, P, size=(nc, bs))
    _, _, gz = gram_s(st, k, modp=True, z=z)
    ref = np.einsum('cij,cj->ci', diag_p, z) % P
    exact = bool((gz == ref).all())
    zc = rng.normal(size=(nc, bs)) + 1j * rng.normal(size=(nc, bs))
    _, _, gzf = gram_s(st, k, z=zc)
    reff = np.einsum('cij,cj->ci', diag_f, zc)
    return exact, float(np.linalg.norm(gzf - reff) / np.linalg.norm(reff))


def symmetry_property(st, rec=None):
    """The property behind the Walsh step, checked exactly per state: for every free site i (row i of B zero,
    row and column i of H zero), flipping x_i changes psi0 only by the sign (-1)^{sum_j G_ij x_j} and leaves
    lam(x) = x B unchanged, i.e. X_i prod_j Z_j^{G_ij} fixes psi0."""
    rec = rec or fs9.load_record(st.name)
    G, B, H = (np.array(rec[q], dtype=np.int64) for q in 'GBH')
    Hs = np.triu(H, 1)
    out = dict(free=st.free, B_rows_zero=True, H_rows_cols_zero=True, flip_sign_rule=True, lam_invariant=True)
    for i in st.free:
        out['B_rows_zero'] &= not B[i].any()
        out['H_rows_cols_zero'] &= not (Hs[i].any() or Hs[:, i].any())
        fl = np.arange(st.nx) ^ int(st.P2[i])
        Gi = np.triu(G, 1)[i] + np.triu(G, 1)[:, i]
        pred = 1 - 2 * ((st.XS @ Gi) % 2)
        out['flip_sign_rule'] &= bool((st.sgn[fl] == st.sgn * pred).all() and (st.aexp[fl] == st.aexp).all())
        out['lam_invariant'] &= bool((st.lam[fl] == st.lam).all())
    return {q: (bool(v) if not isinstance(v, list) else v) for q, v in out.items()}
