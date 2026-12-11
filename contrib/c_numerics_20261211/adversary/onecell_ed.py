"""Adversary: independent one-cell ED of the literal bond (bond.py), open P [0 b0..b_{n-1} 0] P,
full Hilbert space of the 8 letters on every site restricted only by charge (no wall-sector
restriction imposed by hand). Measures the orbital potential E(orbital 1) - E(orbital 0) of the
one-fermion code states and its dependence on lam, U, g, termination, wall_mu, field."""
import sys, json
from itertools import product
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
sys.path.insert(0, __file__.rsplit('/', 3)[0] + '/d8_wall_band_20261204')
import bond as B

def onsite(p):
    a, D, lam, U = p['a'], p['D'], p['lam'], p['U']
    we = 2*lam + p.get('wall_mu', 0)*lam**2
    return {"0": 0, "1": p.get('field', 0), "A": a, "B": a, "XA": a+D, "XB": a+D, "P": we, "Q": U+we}

def build(p, n, letters_per_site, Qsec):
    L = B.LETTERS
    bnd = B.full_bond(p['w'], p['D'], p['g'], p['lam'], p['U'], field=p.get('field', 0), a=p['a'],
                      termination=p.get('termination', 0), wall_mu=p.get('wall_mu', 0))
    # remove the on-site part (diagonal of single-letter energies), keep termination and offdiag
    E = onsite(p)
    pairs = list(product(L, repeat=2))
    for k, (x, y) in enumerate(pairs):
        bnd[k, k] -= 0.5*(E[x]+E[y])
    b4 = bnd.reshape(8, 8, 8, 8)
    shape = [len(l) for l in letters_per_site]
    allst = np.array(list(product(*[range(s) for s in shape])))
    q = sum(np.array([B.CHARGE[letters_per_site[i][d] ] for d in allst[:, i]]) for i in range(len(shape)))
    st = allst[q == Qsec]
    index = {tuple(s): i for i, s in enumerate(st)}
    rows, cols, vals = [], [], []
    diag = np.array([sum(E[letters_per_site[i][s[i]]] for i in range(len(s))) for s in st], float)
    for j, s in enumerate(st):
        for i in range(len(s)-1):
            x0 = L.index(letters_per_site[i][s[i]]); x1 = L.index(letters_per_site[i+1][s[i+1]])
            for y0, y1 in product(range(8), range(8)):
                c = b4[y0, y1, x0, x1]
                if c == 0: continue
                if (y0, y1) == (x0, x1):
                    diag[j] += c; continue
                a0, a1 = L[y0], L[y1]
                if a0 not in letters_per_site[i] or a1 not in letters_per_site[i+1]: continue
                t = list(s); t[i] = letters_per_site[i].index(a0); t[i+1] = letters_per_site[i+1].index(a1)
                k = index.get(tuple(t))
                if k is None: continue
                rows.append(k); cols.append(j); vals.append(c)
    H = sp.coo_matrix((vals, (rows, cols)), shape=(len(st),)*2).tocsr() + sp.diags(diag)
    return H, st, index

def run(p, n=2):
    W = list(B.WALL); Bk = list(B.BULK)
    lps = [W] + [Bk]*(n+2) + [W]
    H, st, index = build(p, n, lps, 2)
    assert abs(H - H.T).max() < 1e-12
    Hd = H.toarray() if H.shape[0] < 6000 else None
    ev, V = np.linalg.eigh(Hd)
    codes = []
    for i in range(n):
        word = ["P", "0"] + ["1" if j == i else "0" for j in range(n)] + ["0", "P"]
        codes.append(index[tuple(lps[s].index(x) for s, x in enumerate(word))])
    # des Cloizeaux on the n lowest states with most code weight
    wts = (V[codes, :]**2).sum(0)
    sel = np.argsort(-wts)[:n]; sel = np.sort(sel)
    O = V[np.ix_(codes, sel)]; S = O @ O.T
    w_, U_ = np.linalg.eigh(S); Sh = U_ @ np.diag(w_**-0.5) @ U_.T
    Heff = Sh @ O @ np.diag(ev[sel]) @ O.T @ Sh
    sc = p['lam']**2*p['g']**2
    return dict(p=p, dim=len(st), sel=sel.tolist(), code_weight=wts[sel].tolist(),
                diag_over_l2g2=((np.diag(Heff)-np.trace(Heff)/n)/sc).tolist(),
                offdiag_over_l2g2=(Heff[0, 1]/sc), E=ev[sel].tolist())

if __name__ == '__main__':
    base = dict(a=0.75, D=2.0, w=0.3, g=0.1, lam=1e-3, U=20.0)
    out = []
    for upd in [{}, dict(g=0.03), dict(lam=3e-3), dict(lam=1e-2), dict(U=200.), dict(U=2000.),
                dict(lam=1e-2, U=2000.), dict(termination=1.0), dict(termination=-0.5),
                dict(wall_mu=100.0), dict(field=1e-6), dict(g=0.0)]:
        p = dict(base); p.update(upd)
        r = run(p); r['upd'] = upd; out.append(r)
        print(upd, 'dim', r['dim'], 'w', np.round(r['code_weight'], 6), 'diag/l2g2', np.round(r['diag_over_l2g2'], 5),
              'off', round(r['offdiag_over_l2g2'], 5), flush=True)
    json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1)
