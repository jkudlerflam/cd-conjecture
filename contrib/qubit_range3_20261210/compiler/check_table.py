"""Exact check of factor-gate designs (table_gate.py) with the literal qubit Hamiltonian
    H = sum_i [ K/l - K Gamma_i + Gamma_i (h - lam_max)_{two middle words} Gamma_i ].
Includes the d=8, range-14 design (l=6).  Writes check_table.json."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, json, time, sys
from table_gate import TableGate
sys.path.insert(0, '../../qubit_fixed_range_compiler_20261210')
from check_compiler import parent_ring

def qubit_ring(g, h, L, K):
    r, l = g.r, g.l; W = g.W; d = len(W); dim = 2**L; st = np.arange(dim, dtype=np.int64)
    # rotate so that window i is the top r bits: content = bits i..i+r-1
    def window(i, n, off=0):
        v = np.zeros(dim, dtype=np.int64)
        for t in range(n): v = (v << 1) | ((st >> (L-1-((i+off+t) % L))) & 1)
        return v
    idx = -np.ones(2**l, dtype=np.int64)
    for a, w in enumerate(W): idx[w] = a
    lam = np.linalg.eigvalsh(h).max(); hp = h - lam*np.eye(d*d)
    diag = np.full(dim, K*L/l); rows, cols, vals = [], [], []
    for i in range(L):
        ok = g.T[window(i, r)]
        diag -= K*ok
        ss = st[ok]; p1 = i + g.k1; p2 = i + g.k1 + l
        a = idx[window(p1, l)[ok]]; b = idx[window(p2, l)[ok]]
        clr = ss.copy()
        for q in range(p1, p1+2*l): clr &= ~(np.int64(1) << (L-1-(q % L)))
        nz = np.abs(hp) > 0
        for a2 in range(d):
            for b2 in range(d):
                amp = hp[a2*d+b2, a*d+b]
                new = clr.copy()
                for p, w in ((p1, W[a2]), (p2, W[b2])):
                    for t in range(l):
                        if (w >> (l-1-t)) & 1: new |= np.int64(1) << (L-1-((p+t) % L))
                rows.append(new); cols.append(ss); vals.append(amp)
    H = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim)).tocsr()
    return H + sp.diags(diag), diag, lam

def check(name, g, h, L, K):
    t0 = time.time(); l = g.l; d = len(g.W); N = L//l
    H, diag, lam = qubit_ring(g, h, L, K)
    legal = np.isclose(diag, 0)
    ep = parent_ring(h, d, N) - N*lam
    Hl = H[legal][:, legal]; Hi = H[~legal][:, ~legal]
    coup = abs(H[legal][:, ~legal]).max()
    evl = np.linalg.eigvalsh(Hl.toarray())
    evi = sla.eigsh(Hi, k=2, which='SA', tol=1e-9)[0].min()
    res = dict(case=name, d=d, l=l, r=g.r, L=L, N=N, K=K, hermiticity_error=float(abs(H - H.conj().T).max()),
               legal_dim=int(legal.sum()), predicted_legal_dim=l*d**N, legal_illegal_coupling=float(coup),
               legal_vs_parent_max_diff=float(np.abs(np.sort(evl) - np.sort(np.repeat(ep, l))).max()),
               parent_E0=float(ep.min()), lowest_illegal_minus_E0_minus_K=float(evi - ep.min() - K),
               seconds=round(time.time()-t0, 1))
    res['pass'] = bool(res['legal_dim'] == res['predicted_legal_dim'] and coup == 0 and
                       res['legal_vs_parent_max_diff'] < 1e-9 and res['lowest_illegal_minus_E0_minus_K'] > -1e-8)
    print(json.dumps(res), flush=True); return res

if __name__ == '__main__':
    rng = np.random.default_rng(20261211); out = []
    def rand_h(d):
        A = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); return (A + A.conj().T)/2
    W8 = [int(w, 2) for w in ['010000', '011000', '010100', '011100', '010110', '011010', '011110', '010111']]
    g8 = TableGate(W8, 6, 0, 2); print('d=8 design', g8.r, g8.check())
    # d=2 and d=3 sub-alphabets of the same layout (any sub-code of a passing code is re-checked)
    for sub, Ls in ((W8[:2], (12, 18)), (W8[:3], (12, 18))):
        g = TableGate(sub, 6, 0, 2); c = g.check(); print('sub-code', len(sub), c)
        if c['ok']:
            for L in Ls: out.append(check('random complex d=%d, r=14 layout' % len(sub), g, rand_h(len(sub)), L, 0.5))
    out.append(check('random complex d=8, r=14', g8, rand_h(8), 12, 0.5))
    out.append(check('random complex d=8, r=14', g8, rand_h(8), 12, 0.05))
    json.dump(out, open('check_table.json', 'w'), indent=1)
    print('ALL PASS' if all(r['pass'] for r in out) else 'FAILURE')
