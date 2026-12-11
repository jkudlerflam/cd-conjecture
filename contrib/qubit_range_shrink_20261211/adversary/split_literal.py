"""Adversary: independent literal check of gadgets/ Theorem S (split compiler), d=3 (range 8) and d=4 (range 10).
Re-implements from the README: gate G = aligned legal factors of window [s, s+r_d); data term Gamma h' Gamma on the
varying bits of the two words; penalty F = union of rewrite-graph components of r_p-blocks that contain no legal
factor (any phase).  On rings of L qubits: (i) zero penalty <=> legal (all 2^L configs, diag only, larger L);
(ii) full H: legal/illegal coupling, legal spectrum vs l copies of parent ring, lowest illegal energy vs
E0^par(N) (l | L) or E_open(floor(L/l)).
Usage: python3 split_literal.py zero d Lmin Lmax  |  python3 split_literal.py full d L seed scale hkind
"""
import itertools, sys, json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

DES = {3: (['0010', '0110', '1110'], -1, 8, 5), 4: (['00100', '01100', '10100', '11100'], -2, 10, 7)}


def setup(d):
    W, s, rd, rp = DES[d]; l = len(W[0])
    V = [q for q in range(l) if len(set(w[q] for w in W)) > 1]
    e = s + rd
    k0, k1 = s // l, (e - 1) // l
    G = set()
    for labs in itertools.product(range(d), repeat=k1 - k0 + 1):
        st = ''.join(W[a] for a in labs); G.add(st[s - k0 * l:e - k0 * l])
    # legal factors of length rp at any phase
    nf = rp // l + 2
    LF = set()
    for labs in itertools.product(range(d), repeat=nf):
        st = ''.join(W[a] for a in labs)
        for p in range(len(st) - rp + 1): LF.add(st[p:p + rp])
    # rewrite graph on rp-blocks via union-find
    par = {}
    def f(x):
        par.setdefault(x, x)
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    def u(a, b): par[f(a)] = f(b)
    for blk in itertools.product('01', repeat=rp): f(''.join(blk))
    RW = sorted(set(V) | set(l + q for q in V))
    wl = {tuple(w[q] for q in V): w for w in W}
    for j in range(RW[0] - rp + 1, RW[-1] + 1):
        lo = min(s, j); hi = max(e, j + rp)
        free = [p for p in range(lo, hi) if not (s <= p < e)]
        for g in G:
            for fb in itertools.product('01', repeat=len(free)):
                x = {}
                for k, p in enumerate(range(s, e)): x[p] = g[k]
                for k, p in enumerate(free): x[p] = fb[k]
                b0 = ''.join(x[p] for p in range(j, j + rp))
                for w1 in W:
                    for w2 in W:
                        y = dict(x)
                        for q in V: y[q] = w1[q]; y[l + q] = w2[q]
                        u(b0, ''.join(y[p] for p in range(j, j + rp)))
    comps = {}
    for blk in list(par): comps.setdefault(f(blk), []).append(blk)
    F = set()
    for c, mem in comps.items():
        if not any(m in LF for m in mem): F.update(mem)
    return dict(W=W, s=s, rd=rd, rp=rp, l=l, V=V, G=G, F=F, d=d)


def win(states, L, i, r):
    v = np.zeros_like(states)
    for k in range(r):
        v = (v << 1) | ((states >> (L - 1 - ((i + k) % L))) & 1)
    return v


def toint(st): return int(st, 2)


def legal_set(D, L):
    W, l, d = D['W'], D['l'], D['d']
    if L % l: return np.array([], dtype=np.int64)
    N = L // l; out = set()
    for labs in itertools.product(range(d), repeat=N):
        st = ''.join(W[a] for a in labs)
        for t in range(l): out.add(toint(st[t:] + st[:t]))
    return np.array(sorted(out), dtype=np.int64)


def penalty(D, L, states):
    Fi = np.array(sorted(toint(b) for b in D['F']), dtype=np.int64)
    pen = np.zeros(len(states), dtype=np.int64)
    for j in range(L): pen += np.isin(win(states, L, j, D['rp']), Fi)
    return pen


def zero_check(d, Lmin, Lmax):
    D = setup(d); out = []
    for L in range(Lmin, Lmax + 1):
        st = np.arange(2 ** L, dtype=np.int64)
        z = st[penalty(D, L, st) == 0]
        lg = legal_set(D, L)
        out.append(dict(d=d, L=L, zero=len(z), legal=len(lg), equal=bool(len(z) == len(lg) and np.all(z == lg)), F=len(D['F'])))
        print(json.dumps(out[-1]), flush=True)
    return out


def parent_E(h, d, N, ring):
    H = np.zeros((d ** N, d ** N), complex)
    nb = N if ring else N - 1
    for k in range(nb):
        a, b = k, (k + 1) % N
        for x in range(d ** N):
            dg = [(x // d ** (N - 1 - t)) % d for t in range(N)]
            for a2 in range(d):
                for b2 in range(d):
                    amp = h[a2 * d + b2, dg[a] * d + dg[b]]
                    if amp == 0: continue
                    dg2 = list(dg); dg2[a] = a2; dg2[b] = b2
                    y = sum(v * d ** (N - 1 - t) for t, v in enumerate(dg2))
                    H[y, x] += amp
    return np.linalg.eigvalsh(H)


def make_h(d, seed, scale, kind):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d)); h = X + X.conj().T
    if kind == 'diag': h = np.diag(np.diag(h).real)
    if kind == 'rank1':
        v = rng.normal(size=d * d) + 1j * rng.normal(size=d * d); h = -np.outer(v, v.conj())
    if kind == 'sparse':   # only a few nonzero off-diagonal elements
        M = np.zeros_like(h); M[0, 1] = 1; M[1, 0] = 1; M[2, 2] = -1; h = M
    h = scale * h
    ev = np.linalg.eigvalsh(h)
    return h - ev[-1] * np.eye(d * d), ev[-1] - ev[0]


def full(d, L, seed, scale, kind, lams):
    D = setup(d); W, s, rd, l, V = D['W'], D['s'], D['rd'], D['l'], D['V']
    hp, Delta = make_h(d, seed, scale, kind)
    st = np.arange(2 ** L, dtype=np.int64)
    pen = penalty(D, L, st)
    Gi = np.array(sorted(toint(g) for g in D['G']), dtype=np.int64)
    idxV = {tuple(int(w[q]) for q in V): a for a, w in enumerate(W)}
    rows, cols, vals = [], [], []
    for i in range(L):
        act = st[np.isin(win(st, L, i, rd), Gi)]
        p0 = (i - s) % L
        pos0 = [(p0 + q) % L for q in V]; pos1 = [(p0 + l + q) % L for q in V]
        def lab(x, pos): return tuple(int((x >> (L - 1 - p)) & 1) for p in pos)
        for x in act:
            a = idxV[lab(x, pos0)]; b = idxV[lab(x, pos1)]
            for a2 in range(d):
                for b2 in range(d):
                    amp = hp[a2 * d + b2, a * d + b]
                    if amp == 0: continue
                    y = int(x)
                    for q, p in zip(V, pos0):
                        bit = int(W[a2][q]); y = (y & ~(1 << (L - 1 - p))) | (bit << (L - 1 - p))
                    for q, p in zip(V, pos1):
                        bit = int(W[b2][q]); y = (y & ~(1 << (L - 1 - p))) | (bit << (L - 1 - p))
                    rows.append(y); cols.append(int(x)); vals.append(amp)
    Hd = sp.csr_matrix((vals, (rows, cols)), shape=(2 ** L, 2 ** L))
    herm = abs(Hd - Hd.conj().T).max() if Hd.nnz else 0.0
    lg = legal_set(D, L); isl = np.zeros(2 ** L, bool); isl[lg] = True
    ill = np.where(~isl)[0]
    leak = abs(Hd[ill][:, lg]).max() if len(lg) else 0.0
    res = dict(d=d, L=L, seed=seed, scale=scale, kind=kind, Delta=float(Delta), herm=float(herm), leak=float(leak),
               legal=int(len(lg)), Lhyp=rd + D['rp'] - 1)
    if len(lg):
        N = L // l
        Epar = parent_E(hp, d, N, True)
        el = np.sort(np.linalg.eigvalsh(Hd[lg][:, lg].toarray()))
        res['legal_spec_dev'] = float(np.max(np.abs(el - np.sort(np.repeat(Epar, l)))))
        ref = Epar[0]
    else:
        ref = parent_E(hp, d, L // l, False)[0]
    res['ref'] = float(ref)
    Hdi = Hd[ill][:, ill]
    margins = {}
    for lam in lams:
        Hl = Hdi + sp.diags(lam * Delta * pen[ill].astype(float)) if Delta > 0 else Hdi + sp.diags(lam * pen[ill].astype(float))
        try:
            e0 = spl.eigsh(Hl, k=1, which='SA', tol=1e-10, maxiter=100000)[0][0]
        except Exception:
            e0 = np.linalg.eigvalsh(Hl.toarray())[0]
        margins[str(lam)] = float((e0 - ref) / (Delta if Delta > 0 else 1))
    res['margin_over_Delta'] = margins
    print(json.dumps(res), flush=True)
    return res


if __name__ == '__main__':
    if sys.argv[1] == 'zero':
        zero_check(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    else:
        full(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), sys.argv[6],
             [0.0, 0.25, 0.5, 1.0, 2.0])
