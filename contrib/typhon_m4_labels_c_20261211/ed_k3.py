"""Independent configuration-space ED of the q=1 (m=4) word model with the K3 term, open chain.

Shares only the parameter table (occmodel.params / Vtot) with the MPO code; moves are applied to configuration
tuples and kept iff the result passes the full gap check (as in ed_open.py and the audit's myed.py / k8.py).
Returns H0 (hops, contacts, XL, X02) and HK (K3 part with unit c3) separately so c3 can be varied cheaply.
Sector filter: composition (exact residue counts) or Z6 = (n_e - n_o) mod 6.  Every generated configuration is
asserted to lie in the same sector (checks the Z6 conservation claim)."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
import k3model                                      # sets sys.path for the repo code
from occmodel import params, Vtot

K3 = k3model.K3_MOVE


def configs(L, N, F, comp=None, z=None):
    mingap = max(F) + 1 if F == (1, 2, 3) else None
    assert mingap == 4
    out = []; xs = []; cnt = [0] * 4
    def rec(start):
        if len(xs) == N:
            if z is None or k3model.z6(xs) == z: out.append(tuple(xs))
            return
        lo = xs[-1] + mingap if xs else start
        need = (N - len(xs) - 1) * mingap
        for j in range(lo, L - need):
            a = j % 4
            if comp is not None and cnt[a] >= comp[a]: continue
            cnt[a] += 1; xs.append(j); rec(j + 1); xs.pop(); cnt[a] -= 1
    rec(0)
    return out


def build(L, N, J, J2=None, comp=None, z=None):
    p = params(1); t, F = p['t'], p['F']; V = Vtot(1)
    J2 = J if J2 is None else J2
    moves = [(J * t, a, b) for a, b in p['moves']['XL']] + [(J2 * t, a, b) for a, b in p['moves']['X02']]
    cf = configs(L, N, F, comp, z); idx = {c: i for i, c in enumerate(cf)}
    R0, C0, D0, RK, CK = [], [], [], [], []
    def apply(s, A, B, x0):
        I = [x0 + u for u in A]
        if not all(i in s for i in I): return None
        rest = s.difference(I); Fn = [x0 + u for u in B]
        for f in Fn:
            if f < 0 or f >= L or f in rest: return None
            for d in F:
                if f + d in rest or f - d in rest: return None
        return tuple(sorted(rest.union(Fn)))
    for a, c in enumerate(cf):
        s = set(c)
        R0.append(a); C0.append(a); D0.append(2 * t * N + sum(V.get(c[i + 1] - c[i], 0.0) for i in range(N - 1)))
        for x in c:
            for d in (4, -4):
                n = apply(s, (0,), (d,), x)
                if n is not None: R0.append(idx[n]); C0.append(a); D0.append(-t)
        for amp, A0, B0 in moves:
            for A, B in ((A0, B0), (B0, A0)):
                for pnt in c:
                    n = apply(s, A, B, pnt - A[0])
                    if n is not None:
                        assert n in idx, 'move left the sector'
                        R0.append(idx[n]); C0.append(a); D0.append(-amp)
        for A, B in ((K3[0], K3[1]), (K3[1], K3[0])):
            for pnt in c:
                n = apply(s, A, B, pnt - A[0])
                if n is not None:
                    if comp is not None and n not in idx: continue   # composition-restricted: K3 leaves it
                    assert n in idx, 'K3 left the Z6 sector'
                    RK.append(idx[n]); CK.append(a)
    D = len(cf)
    H0 = sparse.coo_matrix((D0, (R0, C0)), shape=(D, D)).tocsr()
    HK = sparse.coo_matrix((-J2 * t * np.ones(len(RK)), (RK, CK)), shape=(D, D)).tocsr()
    assert abs(H0 - H0.T).max() < 1e-12
    if HK.nnz: assert abs(HK - HK.T).max() < 1e-12
    return H0, HK, cf


def lowest(H, k=2):
    n = H.shape[0]
    if n <= 2000: w, v = np.linalg.eigh(H.toarray()); return w[:k], v[:, :k]
    w, v = eigsh(H, k=k, which='SA', tol=1e-12)
    o = np.argsort(w); return w[o], v[:, o]


def comp_weights(cf, vec, top=4):
    W = {}
    for c, a in zip(cf, vec):
        key = tuple(sum(1 for x in c if x % 4 == r) for r in range(4)); W[key] = W.get(key, 0.0) + a * a
    return sorted(((''.join(map(str, k)), round(v, 4)) for k, v in W.items()), key=lambda kv: -kv[1])[:top]
