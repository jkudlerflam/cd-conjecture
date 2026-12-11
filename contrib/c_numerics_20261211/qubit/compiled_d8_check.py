"""Compiled qubit version of the literal eight-state bond: exact numerical check.

Parent: the 64x64 bond of contrib/d8_wall_band_20261204/bond.py at relaxed controls
    t = 0.5, w = 1/8, D = 16, g = t, lam = t^5, U = 20, a = 4 (field = termination = wall_mu = 0).
Code: the Fibonacci cross-bifix-free code of length l = 8 (0 x 0 11, x in {0,1}^4 without 11), 8 words.
Qubit ring (as in qubit_fixed_range_compiler_20261210/check_compiler.py, constant L*K included):
    H = sum_i [ K - (l-1) K C_i + C_i C_{i+l} (h_hat_i - lam_max(h) - K) ],   range 2l = 16.

Checks
 * l | L, L = 16, 24 (N = 2, 3): FULL 2^L Hilbert space.  Every off-diagonal element connects two states that
   have an abutting codeword pair at the same i, so the set S of such states is closed; all other basis states
   are exact eigenstates with their diagonal energy.  Low spectrum = eigsh(H_SS) merged with diag outside S.
   Compare all levels below E0 + K with 8 copies of the parent ring spectrum (parent ED on N sites) and the
   lowest non-legal level with the sharp floor (l+1)K + E0_open(N-1).
 * L = 32 (N = 4): the legal-pattern subspace (8 alignments x 8^4 = 32768 bit strings).  The literal qubit
   Hamiltonian is applied to every legal bit string, detecting codewords at ALL 32 window positions; we check
   closure (no amplitude leaves the subspace) and compare its spectrum with 8 copies of the parent N = 4 ring.
 * l does not divide L (L = 17, 18, 20, 23): full space, compare ground level with (r+1)K + E0_open(N) and its
   degeneracy with L 2^r g_open.
Writes compiled_d8_check.json.  Runtime a few minutes, memory < 4 GB.
"""
import sys, os, json, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
CONTRIB = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(CONTRIB, 'd8_wall_band_20261204'))
sys.path.insert(0, os.path.join(CONTRIB, 'qubit_fixed_range_compiler_20261210'))
import bond, codes

T = 0.5
CONTROLS = dict(w=1/8, D=16, g=T, lam=T**5, U=20, a=4)
h = bond.full_bond(**CONTROLS)
d = 8
CODE = codes.fibonacci_code(8)
assert codes.is_cross_bifix_free(CODE) and len(CODE) == d
l = 8
lam = np.linalg.eigvalsh(h).max()
hs = h - lam * np.eye(d * d)                      # parent bond written <= 0
TOL = 1e-9


def parent_ham(N, ring=True):
    D = d ** N
    digs = np.array(np.unravel_index(np.arange(D), (d,) * N)).T
    rows, cols, vals = [], [], []
    bonds = [(j, (j + 1) % N) for j in range(N if ring else N - 1)]
    for j, k in bonds:
        ab = digs[:, j] * d + digs[:, k]
        for out in range(d * d):
            amp = hs[out, ab]
            nz = amp != 0
            if not nz.any():
                continue
            nd = digs[nz].copy(); nd[:, j] = out // d; nd[:, k] = out % d
            rows.append(np.ravel_multi_index(nd.T, (d,) * N)); cols.append(np.nonzero(nz)[0]); vals.append(amp[nz])
    if not rows:
        return np.zeros((D, D))
    return sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D)).toarray()


def parent_spec(N, ring=True):
    if N == 1 and not ring:
        return np.zeros(d)
    return np.linalg.eigvalsh(parent_ham(N, ring))


cw = np.array([int(c, 2) for c in CODE], dtype=np.int64)
idx = -np.ones(2 ** l, dtype=np.int8)
for a_, c_ in enumerate(cw):
    idx[c_] = a_


def windows(states, L):
    """codeword index (or -1) of window i for each state, i = 0..L-1 (qubit 0 = most significant bit)."""
    out = np.empty((L, states.size), dtype=np.int8)
    for i in range(L):
        v = np.zeros(states.size, dtype=np.int64)
        for t in range(l):
            v = (v << 1) | ((states >> (L - 1 - (i + t) % L)) & 1)
        out[i] = idx[v]
    return out


def setblock(s, i, c, L):
    for t in range(l):
        q = (i + t) % L; bit = (c >> (l - 1 - t)) & 1
        s = (s & ~(np.int64(1) << (L - 1 - q))) | (np.int64(bit) << (L - 1 - q))
    return s


def apply_terms(states, W, L, K):
    """Diagonal and off-diagonal elements of H on the given basis states (literal qubit operator)."""
    g = hs - K * np.eye(d * d)
    diag = np.full(states.size, float(L * K))
    diag -= (l - 1) * K * (W >= 0).sum(axis=0)
    r, c, v = [], [], []
    for i in range(L):
        j = (i + l) % L
        m = (W[i] >= 0) & (W[j] >= 0)
        pos = np.nonzero(m)[0]
        ab = W[i][m].astype(np.int64) * d + W[j][m]
        diag[pos] += g[ab, ab]
        for out in range(d * d):
            amp = g[out, ab].copy()
            amp[ab == out] = 0
            nz = amp != 0
            if not nz.any():
                continue
            ns = setblock(setblock(states[pos[nz]], i, cw[out // d], L), j, cw[out % d], L)
            r.append(ns); c.append(pos[nz]); v.append(amp[nz])
    return diag, r, c, v


def full_low_spectrum(L, K, k=60):
    t0 = time.time()
    st = np.arange(2 ** L, dtype=np.int64)
    W = windows(st, L)
    diag, r, c, v = apply_terms(st, W, L, K)
    act = np.zeros(st.size, bool)
    for i in range(L):
        act |= (W[i] >= 0) & (W[(i + l) % L] >= 0)
    del W, st
    S = np.nonzero(act)[0]
    pos = -np.ones(act.size, dtype=np.int64); pos[S] = np.arange(S.size)
    R = np.concatenate(r); C = np.concatenate(c); V = np.concatenate(v)
    assert act[R].all() and act[C].all()             # off-diagonal elements stay inside S
    H = sp.coo_matrix((V, (pos[R], pos[C])), shape=(S.size, S.size)).tocsr() + sp.diags(diag[S])
    herm = abs(H - H.T).max()
    # exact: split S into connected components of the off-diagonal graph (occurrence-pattern blocks,
    # PROOF.md Lemma 3) and diagonalize each block densely; this is the complete spectrum on S.
    from scipy.sparse.csgraph import connected_components
    ncomp, lab = connected_components(abs(H) > 0, directed=False)
    order = np.argsort(lab, kind='stable'); bounds = np.searchsorted(lab[order], np.arange(ncomp + 1))
    eS = []
    for cpt in range(ncomp):
        ids = order[bounds[cpt]:bounds[cpt + 1]]
        eS.append(np.linalg.eigvalsh(H[ids][:, ids].toarray()))
    eS = np.sort(np.concatenate(eS))
    max_block = int(np.diff(bounds).max())
    rest = np.sort(diag[~act])[:5000]
    allE = np.sort(np.concatenate([eS, rest]))
    return allE, eS, dict(L=L, dim=2 ** L, active_dim=int(S.size), hermiticity_error=float(herm),
                          n_blocks=int(ncomp), largest_block=max_block, seconds=round(time.time() - t0, 1))


def legal_states(L):
    N = L // l
    out = []
    for a0 in range(l):
        for word in np.ndindex(*(d,) * N):
            s = 0
            for x in word:
                s = (s << l) | int(cw[x])
            # rotate right by a0: codeword starts at qubit a0
            s = ((s >> a0) | (s << (L - a0))) & ((1 << L) - 1)
            out.append(s)
    return np.array(sorted(out), dtype=np.int64)


def legal_check(L, K):
    t0 = time.time()
    st = legal_states(L)
    assert np.unique(st).size == st.size == l * d ** (L // l)
    W = windows(st, L)
    diag, r, c, v = apply_terms(st, W, L, K)
    R = np.concatenate(r); C = np.concatenate(c); V = np.concatenate(v)
    loc = np.searchsorted(st, R)
    inside = (loc < st.size) & (st[np.minimum(loc, st.size - 1)] == R)
    H = sp.coo_matrix((V[inside], (loc[inside], C[inside])), shape=(st.size,) * 2).tocsr() + sp.diags(diag)
    from scipy.sparse.csgraph import connected_components
    ncomp, lab = connected_components(abs(H) > 0, directed=False)
    order = np.argsort(lab, kind='stable'); bounds = np.searchsorted(lab[order], np.arange(ncomp + 1))
    e = np.sort(np.concatenate([np.linalg.eigvalsh(H[ids][:, ids].toarray())
                                for ids in (order[bounds[c]:bounds[c + 1]] for c in range(ncomp))]))
    return e, dict(n_blocks=int(ncomp), L=L, legal_dim=int(st.size), leaked_amplitude=float(np.abs(V[~inside]).max() if (~inside).any() else 0.0),
                   seconds=round(time.time() - t0, 1))


def compare_below(eq, ep, K):
    E0 = ep.min()
    pl = np.repeat(ep[ep < E0 + K - TOL], l)
    ql = eq[eq < E0 + K - TOL]
    ok_count = ql.size == pl.size
    diff = float(np.abs(np.sort(ql) - np.sort(pl)).max()) if ok_count and ql.size else None
    return dict(parent_E0=float(E0), parent_levels_below_E0_plus_K=int((ep < E0 + K - TOL).sum()),
                qubit_levels_below=int(ql.size), predicted=int(pl.size), max_diff=diff,
                distinct_parent_levels_below=[round(float(x), 10) for x in np.unique(np.round(ep[ep < E0 + K - TOL], 9))][:12])


if __name__ == "__main__":
    out = dict(controls=dict(t=T, **CONTROLS, field=0, termination=0, wall_mu=0), code=CODE, l=l,
               lam_max=float(lam), results=[])
    Ks = [1.0, 0.25]
    eopen = {n: parent_spec(n, ring=False).min() for n in (1, 2, 3)}
    out['E0_open'] = {str(k): float(v) for k, v in eopen.items()}
    for K in Ks:
        for L in ((16, 24) if K == 1.0 else (16,)):
            N = L // l
            ep = parent_spec(N)
            eq, eS, info = full_low_spectrum(L, K)
            res = dict(kind='compatible ring, full space', K=K, N=N, **info, **compare_below(eq, ep, K))
            legal_like = np.repeat(np.sort(ep), l)
            # lowest level not accounted for by the 8 parent copies
            nonlegal = np.sort(eq)
            from collections import Counter
            cnt = Counter(np.round(legal_like, 8))
            extra = []
            for x in nonlegal:
                kx = round(float(x), 8)
                if cnt.get(kx, 0) > 0:
                    cnt[kx] -= 1
                else:
                    extra.append(x)
            res['lowest_nonlegal'] = float(min(extra)) if extra else None
            res['sharp_floor_(l+1)K+E0open(N-1)'] = float((l + 1) * K + eopen[N - 1])
            res['E0_plus_K'] = float(ep.min() + K)
            print(json.dumps(res), flush=True); out['results'].append(res)
            json.dump(out, open(os.path.join(HERE, 'compiled_d8_check.json'), 'w'), indent=1)
        e32, info = legal_check(32, K)
        ep4 = parent_spec(4)
        res = dict(kind='compatible ring L=32, legal-pattern subspace', K=K, N=4, **info,
                   full_legal_spectrum_vs_8_parent_copies=float(np.abs(np.sort(e32) - np.repeat(np.sort(ep4), l)).max()),
                   **compare_below(e32, ep4, K))
        print(json.dumps(res), flush=True); out['results'].append(res)
        json.dump(out, open(os.path.join(HERE, 'compiled_d8_check.json'), 'w'), indent=1)
        for L in ((17, 18, 20, 23) if K == 1.0 else (17, 18, 20)):
            N, r = divmod(L, l)
            eq, eS, info = full_low_spectrum(L, K, k=40)
            eo = parent_spec(N, ring=False)
            g_open = int((np.abs(eo - eo.min()) < 1e-9).sum())
            pred = (r + 1) * K + eo.min()
            deg = int((np.abs(eq - eq.min()) < 1e-8).sum())
            res = dict(kind='incompatible ring', K=K, N=N, r=r, **info, E0=float(eq.min()), predicted_E0=float(pred),
                       degeneracy=deg, predicted_degeneracy=L * 2 ** r * g_open, g_open=g_open,
                       )
            print(json.dumps(res), flush=True); out['results'].append(res)
            json.dump(out, open(os.path.join(HERE, 'compiled_d8_check.json'), 'w'), indent=1)
    json.dump(out, open(os.path.join(HERE, 'compiled_d8_check.json'), 'w'), indent=1)
