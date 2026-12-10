"""Exact check of the gated-field compiler: build the literal one-site-invariant qubit Hamiltonian
    H = sum_i [ K'/l - K' Gamma_i + Gamma_i (h - lam_max) Gamma_i ]     (range r = gate window)
on rings of L qubits and compare with the parent ring of N = L/l sites (l | L), or check the bound when l does
not divide L.  Writes check_gated.json."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, json, time, sys
from gated import Gate, general_gate
sys.path.insert(0, '../../qubit_fixed_range_compiler_20261210')
from check_compiler import parent_ring

def qubit_ring(g, h, L, Kp):
    r, m, l = g.r, g.m, g.l; dim = 2**L; st = np.arange(dim, dtype=np.int64)
    bit = lambda q: (st >> (L-1-(q % L))) & 1
    B = [bit(q) for q in range(L)]
    A = g.A; d = len(A); idx = -np.ones(2**m, dtype=np.int64)
    for a, c in enumerate(A): idx[c] = a
    lam = np.linalg.eigvalsh(h).max(); hp = h - lam*np.eye(d*d)
    diag = np.full(dim, Kp*L/l); rows, cols, vals = [], [], []
    for i in range(L):
        ok = np.ones(dim, bool)
        for k, v in g.ctx: ok &= B[(i+k) % L] == v
        fv = []
        for f in range(2):
            val = np.zeros(dim, dtype=np.int64)
            for t in range(m): val = val*2 + B[(i+g.fpos[f][t]) % L]
            fv.append(idx[val]); ok &= idx[val] >= 0
        diag -= Kp*ok
        ss = st[ok]; a = fv[0][ok]; b = fv[1][ok]
        # clear field bits
        clr = ss.copy()
        for f in range(2):
            for t in range(m): clr &= ~(np.int64(1) << (L-1-((i+g.fpos[f][t]) % L)))
        for a2 in range(d):
            for b2 in range(d):
                amp = hp[a2*d+b2, a*d+b]
                if np.all(amp == 0): continue
                new = clr.copy()
                for f, w in ((0, A[a2]), (1, A[b2])):
                    for t in range(m):
                        if (w >> (m-1-t)) & 1: new |= np.int64(1) << (L-1-((i+g.fpos[f][t]) % L))
                rows.append(new); cols.append(ss); vals.append(amp)
    H = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim)).tocsr()
    H = H + sp.diags(diag)
    # gate count operator (diagonal) to identify legal states: |S| = L/l
    return H, diag, lam

def check(name, g, h, L, K, Kp=None):
    t0 = time.time(); l = g.l; d = len(g.A)
    w = np.linalg.eigvalsh(h); spread = w.max() - w.min()
    if Kp is None: Kp = K   # designs with G >= 2l need no extra penalty
    H, diag, lam = qubit_ring(g, h, L, Kp)
    herm = abs(H - H.conj().T).max()
    legal = np.isclose(diag, 0)            # K'(N-|S|)=0  <=>  |S| = N
    res = dict(case=name, d=d, l=l, r=g.r, L=L, K=K, Kprime=Kp, hermiticity_error=float(herm))
    if L % l == 0:
        N = L//l; ep = parent_ring(h, d, N) - N*lam
        Hl = H[legal][:, legal]; Hi = H[~legal][:, ~legal]
        coup = abs(H[legal][:, ~legal]).max() if (~legal).any() and legal.any() else 0.0
        evl = np.linalg.eigvalsh(Hl.toarray())
        evi = sla.eigsh(Hi, k=2, which='SA', tol=1e-10)[0].min() if Hi.shape[0] > 3000 else np.linalg.eigvalsh(Hi.toarray()).min()
        res.update(N=N, legal_dim=int(legal.sum()), predicted_legal_dim=l*d**N, legal_illegal_coupling=float(coup),
                   legal_vs_parent_max_diff=float(np.abs(np.sort(evl) - np.sort(np.repeat(ep, l))).max()),
                   parent_E0=float(ep.min()), lowest_illegal_minus_E0_minus_K=float(evi - ep.min() - K))
        res['pass'] = bool(res['legal_dim'] == res['predicted_legal_dim'] and coup == 0 and
                           res['legal_vs_parent_max_diff'] < 1e-9 and res['lowest_illegal_minus_E0_minus_K'] > -1e-9)
    else:
        e = sla.eigsh(H, k=2, which='SA', tol=1e-10)[0].min() if H.shape[0] > 3000 else np.linalg.eigvalsh(H.toarray()).min()
        res.update(legal_dim=int(legal.sum()), lowest=float(e))
        res['pass'] = bool(legal.sum() == 0)
    res['seconds'] = round(time.time()-t0, 1); print(json.dumps(res), flush=True); return res

if __name__ == '__main__':
    rng = np.random.default_rng(20261210); out = []
    def rand_h(d):
        A = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); return (A + A.conj().T)/2
    g2 = general_gate(3, [0, 1], (0,), -1, 6, [0b01, 0b11])          # d=2, r=7
    g2b = general_gate(3, [0], (0, 1), -2, 5, [0, 1])                 # d=2, r=7, one data bit
    g3 = general_gate(4, [0, 1, 2], (0,), -1, 8, [0b001, 0b011, 0b111])  # d=3, r=9
    for g, nm in ((g2, 'd=2 r=7 (l=3, m=2)'), (g2b, 'd=2 r=7 (l=3, m=1)'), (g3, 'd=3 r=9 (l=4)')):
        print(nm, g.r, g.check())
    for K in (0.05, 0.5, 2.0):
        out.append(check('random complex d=2, ' + 'l=3 m=2', g2, rand_h(2), 12, K))
    out.append(check('random d=2 scaled 1e-3', g2, 1e-3*rand_h(2), 12, 0.5))
    out.append(check('random complex d=2, l=3 m=1', g2b, rand_h(2), 15, 0.5))
    out.append(check('random complex d=2, l=3 m=2', g2, rand_h(2), 15, 0.5))
    out.append(check('random complex d=2, L=13 (l does not divide L)', g2, rand_h(2), 13, 0.5))
    out.append(check('random complex d=3, l=4', g3, rand_h(3), 12, 0.5))
    out.append(check('random complex d=3, l=4', g3, rand_h(3), 16, 1.0))
    json.dump(out, open('check_gated.json', 'w'), indent=1)
    print('ALL PASS' if all(r['pass'] for r in out) else 'FAILURE')
