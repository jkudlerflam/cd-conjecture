"""Adversary: independent literal Hamiltonian for Theorem G (gapper/README.md). Own code, no import of gapper/.
H_L = sum_i Gamma_i h'_i Gamma_i + Lam * sum_j [window j of length r_p not a legal factor],  h' = h - lam_max(h).
Qubit q of the ring = bit q of the basis-state integer; window contents are read in string order with wrap-around.
Checks: Hermiticity, leakage legal -> illegal, zero penalty <=> legal, legal spectrum == l copies of parent ring
(built by kron, independent of qubits), lowest illegal eigenvalue (sparse eigsh on the illegal principal block).
usage: python3 gapper_literal.py NAME RP L BOND [seed] [kappas comma]
"""
import sys, json, time, itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from gapper_finite import WORDS, setup, factors


def bond(kind, d, rng):
    D = d * d
    if kind == 'rand':
        A = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D)); return A + A.conj().T
    if kind == 'swap':
        h = np.zeros((D, D))
        for a in range(d):
            for b in range(d):
                h[b * d + a, a * d + b] = 1
        return h
    if kind == 'mswap':
        return -bond('swap', d, rng)
    if kind == 'projmax':  # -|phi+><phi+|
        v = np.zeros(D); v[[a * d + a for a in range(d)]] = 1 / np.sqrt(d); return -np.outer(v, v)
    if kind == 'projrand':
        v = rng.normal(size=D) + 1j * rng.normal(size=D); v /= np.linalg.norm(v); return -np.outer(v, v.conj())
    if kind == 'antiproj':  # one high level, rest degenerate at bottom
        v = rng.normal(size=D) + 1j * rng.normal(size=D); v /= np.linalg.norm(v); return np.outer(v, v.conj())
    if kind == 'ferro0':  # classical -|00><00|
        h = np.zeros((D, D)); h[0, 0] = -1; return h
    if kind == 'diagrand':
        return np.diag(rng.normal(size=D))
    if kind == 'allneg':  # large negative off-diagonal hopping (Perron-Frobenius)
        return -(np.ones((D, D)) - np.eye(D))
    if kind == 'neardeg':  # near-degenerate: tiny random splitting plus one deep level
        A = rng.normal(size=(D, D)); A = (A + A.T) * 1e-3
        v = rng.normal(size=D); v /= np.linalg.norm(v); return A - np.outer(v, v)
    raise ValueError(kind)


def parent_ring(hp, d, N):
    """sum_k h'_{k,k+1} on a ring of N sites, dense (kron/permutation, no qubits)."""
    dim = d ** N
    H = np.zeros((dim, dim), complex)
    idx = np.array(list(itertools.product(range(d), repeat=N)))  # row-major, site 0 most significant
    pw = d ** np.arange(N - 1, -1, -1)
    for k in range(N):
        k2 = (k + 1) % N
        for col, s in enumerate(idx):
            ab = s[k] * d + s[k2]
            for ab2 in range(d * d):
                v = hp[ab2, ab]
                if v == 0:
                    continue
                t = s.copy(); t[k] = ab2 // d; t[k2] = ab2 % d
                H[t @ pw, col] += v
    return H


def open_E(hp, d, n):
    if n <= 1:
        return 0.0
    dim = d ** n; H = np.zeros((dim, dim), complex)
    for k in range(n - 1):
        H += np.kron(np.kron(np.eye(d ** k), hp), np.eye(d ** (n - k - 2)))
    return float(np.linalg.eigvalsh(H)[0])


def windows(states, L, i, r):
    c = np.zeros_like(states)
    for k in range(r):
        c = (c << 1) | ((states >> ((i + k) % L)) & 1)
    return c


def run(name, rp, L, kind, seed=1, kappas=(0.25, 0.5, 1, 2, 3, 4, 5), C=4):
    t0 = time.time()
    W, nd, l, rd, G = setup(name); d = len(W)
    rng = np.random.default_rng(seed)
    h = bond(kind, d, rng); h = (h + h.conj().T) / 2
    ev = np.linalg.eigvalsh(h); Delta = ev[-1] - ev[0]
    hp = h - ev[-1] * np.eye(d * d)
    F = set(factors(W, l, rp))
    Fok = np.zeros(2 ** rp, bool)
    for f in F:
        Fok[int(f, 2)] = True
    lab = -np.ones(2 ** rd, np.int64); cont = np.zeros(d * d, np.int64)
    for y, (a, b) in G.items():
        lab[int(y, 2)] = a * d + b; cont[a * d + b] = int(y, 2)
    n = 2 ** L
    S = np.arange(n, dtype=np.int64)
    # penalty
    P = np.zeros(n, np.int64)
    for j in range(L):
        P += ~Fok[windows(S, L, j, rp)]
    # data term
    Hd = sp.csr_matrix((n, n), dtype=complex)
    for i in range(L):
        c = windows(S, L, i, rd)
        lb = lab[c]; fire = np.nonzero(lb >= 0)[0]
        mask = 0
        for k in range(rd):
            mask |= 1 << ((i + k) % L)
        spread = np.zeros(d * d, np.int64)
        for ab in range(d * d):
            v = 0
            for k in range(rd):
                if (cont[ab] >> (rd - 1 - k)) & 1:
                    v |= 1 << ((i + k) % L)
            spread[ab] = v
        base = S[fire] & ~mask; inl = lb[fire]
        rows = []; cols = []; vals = []
        for ab2 in range(d * d):
            vv = hp[ab2, inl]; nz = np.abs(vv) > 1e-15
            rows.append(base[nz] | spread[ab2]); cols.append(fire[nz]); vals.append(vv[nz])
        Hd = Hd + sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    herm = abs(Hd - Hd.conj().T).max() if Hd.nnz else 0.0
    # legal strings
    legal = set()
    if L % l == 0:
        N = L // l
        for seq in itertools.product(range(d), repeat=N):
            s = ''.join(W[x] for x in seq)
            for p in range(l):
                t = s[p:] + s[:p]  # qubit q holds t[q]
                legal.add(sum(1 << q for q in range(L) if t[q] == '1'))
    legal = np.array(sorted(legal), np.int64)
    isleg = np.zeros(n, bool); isleg[legal] = True
    out = dict(name=name, rp=rp, L=L, bond=kind, seed=seed, Delta=float(Delta), nlegal=int(len(legal)),
               herm=float(herm), pen0_iff_legal=bool(np.array_equal(P == 0, isleg)))
    ill = np.nonzero(~isleg)[0]
    if len(legal):
        leak = abs(Hd[ill][:, legal]).max() if len(ill) else 0.0
        out['leak'] = float(leak)
        Hl = Hd[legal][:, legal].toarray()
        el = np.sort(np.linalg.eigvalsh(Hl))
        N = L // l
        par = np.linalg.eigvalsh(parent_ring(hp, d, N))
        ref_spec = np.sort(np.repeat(par, l))
        out['legal_spec_err'] = float(np.max(np.abs(el - ref_spec)))
        out['E0par'] = float(par[0])
    nfl = L // l
    out['Eopen_floor'] = open_E(hp, d, nfl) if d ** nfl <= 5000 else None
    ref = out['E0par'] if len(legal) else out['Eopen_floor']
    out['ref'] = ref
    Hi = Hd[ill][:, ill].tocsr(); Pi = P[ill].astype(float)
    from scipy.sparse.csgraph import connected_components
    off = Hi - sp.diags(Hi.diagonal())
    off.eliminate_zeros()
    ncomp, cl = connected_components(off, directed=False)
    order = np.argsort(cl, kind='stable'); bounds = np.searchsorted(cl[order], np.arange(ncomp + 1))
    rowabs = np.asarray(abs(off).sum(axis=1)).ravel(); hd = Hi.diagonal().real
    sizes = np.diff(bounds); out['ncomp'] = int(ncomp); out['maxcomp'] = int(sizes.max())
    res = {}; ndiag = 0
    for kap in kappas:
        dg = hd + kap * Delta * Pi
        gl = dg - rowabs
        lbc = np.minimum.reduceat(gl[order], bounds[:-1])
        best = np.inf
        for c in np.argsort(lbc):
            if lbc[c] >= best - 1e-12:
                break
            idx = order[bounds[c]:bounds[c + 1]]
            if len(idx) == 1:
                e = dg[idx[0]]
            else:
                B = Hi[idx][:, idx] + sp.diags(kap * Delta * Pi[idx])
                if len(idx) <= 3000:
                    e = np.linalg.eigvalsh(B.toarray())[0]
                else:
                    e = sla.eigsh(B, k=1, which='SA', tol=1e-10, ncv=40, maxiter=100000)[0][0]
                ndiag += 1
            best = min(best, e)
        res[str(kap)] = float((best - ref) / Delta) if Delta > 0 else float(best - ref)
    out['ndiag'] = ndiag
    out['margin_over_Delta'] = res
    out['proof_ok'] = all(res[k] >= float(k) - C - 1e-7 for k in res)
    out['secs'] = round(time.time() - t0, 1)
    print(json.dumps(out)); sys.stdout.flush()
    return out


if __name__ == '__main__':
    a = sys.argv
    kap = tuple(float(x) for x in a[6].split(',')) if len(a) > 6 else (0.25, 0.5, 1, 2, 3, 4, 5)
    run(a[1], int(a[2]), int(a[3]), a[4], int(a[5]) if len(a) > 5 else 1, kap)
