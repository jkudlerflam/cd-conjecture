"""Exact check of the cross-bifix-free qubit compiler (see PROOF.md).

For a nearest-neighbour bond h on C^d and a binary cross-bifix-free code of
length l with d words, build the one-site translation-invariant qubit ring
    H = sum_i [ K - (l-1) K C_i + C_i C_{i+l} (h - lam_max(h) - K) ]
on L = l N qubits, and compare with the parent ring of N sites:
  * the legal sector (one of l alignments tiled by codewords) carries exactly
    l copies of the parent spectrum;
  * legal and illegal sectors are not coupled;
  * every illegal state lies at least K above the parent ground energy.
Writes check_compiler.json. Runtime about 5 minutes with numpy/scipy.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, json, time

def parent_ring(h, d, N):
    D = d**N; H = np.zeros((D, D), complex)
    digs = np.array([[(s // d**(N-1-t)) % d for t in range(N)] for s in range(D)])
    for j in range(N):
        k = (j+1) % N
        for s in range(D):
            a, b = digs[s, j], digs[s, k]
            for a2 in range(d):
                for b2 in range(d):
                    amp = h[a2*d+b2, a*d+b]
                    if amp != 0:
                        dd = digs[s].copy(); dd[j] = a2; dd[k] = b2
                        H[int(sum(dd[t]*d**(N-1-t) for t in range(N))), s] += amp
    return np.linalg.eigvalsh(H)

def qubit_ring(h, code, N, K):
    d = len(code); l = len(code[0]); L = l*N; dim = 2**L
    st = np.arange(dim, dtype=np.int64)
    def window(i):
        v = np.zeros(dim, dtype=np.int64)
        for t in range(l):
            v = (v << 1) | ((st >> (L-1-(i+t) % L)) & 1)
        return v
    cw = [int(c, 2) for c in code]; idx = -np.ones(2**l, dtype=np.int64)
    for a, c in enumerate(cw): idx[c] = a
    W = [idx[window(i)] for i in range(L)]; C = [w >= 0 for w in W]
    lam = np.linalg.eigvalsh(h).max(); g = h - (lam + K)*np.eye(d*d)
    diag = np.full(dim, float(L*K))
    for i in range(L): diag -= (l-1)*K*C[i]
    def setblock(s, i, c):
        for t in range(l):
            q = (i+t) % L; bit = (c >> (l-1-t)) & 1
            s = (s & ~(np.int64(1) << (L-1-q))) | (np.int64(bit) << (L-1-q))
        return s
    r, c_, v = [], [], []
    for i in range(L):
        j = (i+l) % L; m = C[i] & C[j]; ss = st[m]; a = W[i][m]; b = W[j][m]
        for a2 in range(d):
            for b2 in range(d):
                amp = g[a2*d+b2, a*d+b]
                if np.all(amp == 0): continue
                r.append(setblock(setblock(ss, i, cw[a2]), j, cw[b2])); c_.append(ss); v.append(amp)
    H = sp.coo_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c_))), shape=(dim, dim)).tocsr() + sp.diags(diag)
    legal = np.zeros(dim, bool)
    for a0 in range(l):
        m = np.ones(dim, bool)
        for k in range(N): m &= C[a0+k*l]
        legal |= m
    return H, legal, lam

def check(name, h, code, N, K):
    t0 = time.time(); d = len(code); l = len(code[0])
    ep = parent_ring(h, d, N)
    H, legal, lam = qubit_ring(h, code, N, K)
    ep = ep - N*lam            # parent written with h - lam_max <= 0
    herm = abs(H - H.conj().T).max()
    Hl = H[legal][:, legal]; Hi = H[~legal][:, ~legal]
    coup = abs(H[legal][:, ~legal]).max()
    evl = np.linalg.eigvalsh(Hl.toarray())
    evi = sla.eigsh(Hi, k=2, which='SA', tol=1e-11)[0].min()
    res = dict(case=name, d=d, l=l, N=N, L=l*N, K=K, code=code,
               legal_dim=int(legal.sum()), predicted_legal_dim=l*d**N,
               hermiticity_error=float(herm), legal_illegal_coupling=float(coup),
               legal_vs_parent_max_diff=float(np.abs(np.sort(evl) - np.sort(np.repeat(ep, l))).max()),
               parent_E0=float(ep.min()), lowest_illegal_minus_E0_minus_K=float(evi - ep.min() - K),
               seconds=round(time.time()-t0, 1))
    print(json.dumps(res)); return res

if __name__ == "__main__":
    rng = np.random.default_rng(20261210); out = []
    def rand_h(d):
        A = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); return (A + A.conj().T)/2
    c2 = ['00011', '00101']; c3 = ['000011', '001011', '010011']
    for K in (0.05, 0.5, 2.0):
        out.append(check('random complex d=2', rand_h(2), c2, 3, K))
    # weakly bound case: h close to zero makes the K bound nearly tight
    out.append(check('random d=2 scaled by 1e-3', 1e-3*rand_h(2), c2, 3, 0.5))
    out.append(check('random complex d=2', rand_h(2), c2, 4, 0.5))
    swap = np.zeros((9, 9))
    for a in range(3):
        for b in range(3): swap[b*3+a, a*3+b] = 1
    out.append(check('SU(3) Sutherland (swap) d=3', swap, c3, 3, 1.0))
    out.append(check('random complex d=3', rand_h(3), c3, 3, 0.5))
    json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1)
    ok = all(r['legal_vs_parent_max_diff'] < 1e-10 and r['legal_illegal_coupling'] == 0 and
             r['lowest_illegal_minus_E0_minus_K'] > -1e-9 and r['legal_dim'] == r['predicted_legal_dim'] for r in out)
    print('ALL CHECKS PASS' if ok else 'FAILURE')
