"""Independent ED of the same occupation model (open chain or ring), configuration lists + validity by gaps.
Does not use the MPO projector logic: a move is applied to a consecutive pair with gap g0 (amodel style
(g0, d1, d2) incl. reverses) and kept iff the final configuration passes the full gap check."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from occmodel import params, Vtot

MOV = {1: {'XL': [(5, 1, 3), (5, -3, -1)], 'X02': [(6, -2, -2)]},
       3: {'XL': [(5, 2, 4), (5, -4, -2)], 'XS': [(5, -1, 1)]}}

def ok(g, m): return g >= 4 if m == 4 else (g >= 3 and g != 4)

def configs(L, m, compo, periodic):
    N = sum(compo); out = []; cnt = [0] * m; xs = []
    def rec(start):
        if len(xs) == N:
            if periodic and N >= 2 and not ok(L - xs[-1] + xs[0], m): return
            out.append(tuple(xs)); return
        for j in range(start, L):
            if xs and not ok(j - xs[-1], m): continue
            a = j % m
            if cnt[a] >= compo[a]: continue
            cnt[a] += 1; xs.append(j); rec(j + 1); xs.pop(); cnt[a] -= 1
    rec(0); return out

def valid(ys, L, m, periodic):
    zs = sorted(ys)
    if len(set(zs)) != len(zs): return None
    if not periodic and (zs[0] < 0 or zs[-1] >= L): return None
    if periodic: zs = sorted(y % L for y in ys)
    gs = [zs[i + 1] - zs[i] for i in range(len(zs) - 1)]
    if periodic and len(zs) >= 2: gs.append(L - zs[-1] + zs[0])
    return tuple(zs) if all(ok(g, m) for g in gs) else None

def hamiltonian(q, L, compo, J, Js=None, J2=None, periodic=False):
    p = params(q); m, t = p['m'], p['t']; V = Vtot(q)
    Js = J if Js is None else Js; J2 = J if J2 is None else J2
    amp = {'XL': J * t, 'XS': Js * t, 'X02': J2 * t}
    cf = configs(L, m, compo, periodic); idx = {c: i for i, c in enumerate(cf)}
    R, C, D = [], [], []; N = sum(compo)
    for a, xs in enumerate(cf):
        e = 2 * t * N
        pairs = [(i, i + 1) for i in range(N - 1)] + ([(N - 1, 0)] if periodic and N >= 2 else [])
        for i, j in pairs:
            g = (xs[j] - xs[i]) % L if periodic else xs[j] - xs[i]
            e += V.get(g, 0.0)
        R.append(a); C.append(a); D.append(e)
        for i in range(N):
            for d in (m, -m):
                ys = list(xs); ys[i] += d
                z = valid(ys, L, m, periodic)
                if z is not None: R.append(idx[z]); C.append(a); D.append(-t)
        for i, j in pairs:
            g = (xs[j] - xs[i]) % L if periodic else xs[j] - xs[i]
            for fam, mv in MOV[q].items():
                for g0, d1, d2 in mv:
                    for (gg, e1, e2) in ((g0, d1, d2), (g0 + d2 - d1, -d1, -d2)):
                        if g != gg: continue
                        ys = list(xs); ys[i] += e1; ys[j] += e2
                        z = valid(ys, L, m, periodic)
                        if z is not None: R.append(idx[z]); C.append(a); D.append(-amp[fam])
    H = sparse.coo_matrix((D, (R, C)), shape=(len(cf), len(cf))).tocsr()
    return H

def ground(q, L, compo, J, k=2, **kw):
    H = hamiltonian(q, L, compo, J, **kw)
    assert abs(H - H.T).max() < 1e-10
    n = H.shape[0]
    if n <= 1500: return np.linalg.eigvalsh(H.toarray())[:k], n
    return np.sort(eigsh(H, k=k, which='SA', tol=1e-11)[0]), n
