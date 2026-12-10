"""First-order (degenerate PT) splitting of the exact parent ground space by the hop V, done properly:
eigenvalues of P V P inside each momentum sector, each eigenvector tagged by <N>. Compares the label
(momentum) sectors at fixed approximate N. Independent code; sparse; m=3 (q=3) rings L=9,12,15 and
m=4 (q=1) rings L=8,12. Writes first_order_labels.json."""
import json, os, sys
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spl

def bond_sparse(L, h2, j):
    D = 2 ** L; a, b = j % L, (j + 1) % L; sa, sb = L - 1 - a, L - 1 - b
    s = np.arange(D); loc = 2 * ((s >> sa) & 1) + ((s >> sb) & 1); rest = s & ~((1 << sa) | (1 << sb))
    rows, cols, vals = [], [], []
    for lo in range(4):
        v = h2[lo, loc]; nz = v != 0
        rows.append((rest | ((lo >> 1) << sa) | ((lo & 1) << sb))[nz]); cols.append(s[nz]); vals.append(v[nz])
    return sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))

def ham(L, h2): return sum(bond_sparse(L, h2, j) for j in range(L))

def shift(L):
    s = np.arange(2 ** L); t = np.zeros_like(s)
    for i in range(L):
        t |= ((s >> (L - 1 - i)) & 1) << (L - 1 - ((i + 1) % L))
    return t

def kbasis(L, p):
    D = 2 ** L; t = shift(L); seen = np.zeros(D, bool); R, C, V = [], [], []; col = 0
    for s0 in range(D):
        if seen[s0]: continue
        orb = [s0]; x = t[s0]
        while x != s0: orb.append(x); x = t[x]
        seen[orb] = True; n = len(orb)
        if (p * n) % L: continue
        for k, x in enumerate(orb):
            R.append(x); C.append(col); V.append(np.exp(-2j * np.pi * p * k / L) / np.sqrt(n))
        col += 1
    return sps.csr_matrix((V, (R, C)), shape=(D, col))

sp = np.array([[0, 0], [1, 0]], complex); hop = np.kron(sp, sp.T) + np.kron(sp.T, sp)
res = {}
for (m, q, L) in ((3, 3.0, 9), (3, 3.0, 12), (3, 3.0, 15), (4, 1.0, 8), (4, 1.0, 12)):
    M = L // m; V = ham(L, hop); Nd = sps.diags(np.array([bin(s).count('1') for s in range(2 ** L)], float))
    for r in (0.1, 0.05):
        psi = np.array([q * r * r, -r, r, 1.0]); H = ham(L, np.outer(psi, psi).astype(complex))
        sec = {}
        for s in range(m):
            B = kbasis(L, s * M)
            Hk = (B.conj().T @ H @ B).toarray()
            w, U = np.linalg.eigh(Hk); k = M + 1 if s == 0 else M
            Q = B @ U[:, :k]
            Vk = Q.conj().T @ (V @ Q); Nk = Q.conj().T @ (Nd @ Q)
            ev, evec = np.linalg.eigh(Vk)
            Nexp = np.real(np.einsum('ia,ij,ja->a', evec.conj(), Nk, evec))
            sec[s] = dict(next_eig=float(w[k]), pvp_eigs=ev.tolist(), N_of_eig=Nexp.tolist())
        # match eigenstates across sectors by rounded <N>
        byN = {}
        for s, d in sec.items():
            for e, n in zip(d["pvp_eigs"], d["N_of_eig"]):
                byN.setdefault(int(round(n)), {}).setdefault(s, []).append(e)
        spread = {n: float(max(min(v) for v in d.values()) - min(min(v) for v in d.values()))
                  for n, d in byN.items() if len(d) == m and n >= 1}
        res[f"m{m}_L{L}_r{r}"] = dict(sectors=sec, eig_by_N_and_K=byN, label_spread_first_order=spread)
        print(m, L, r, "spread by N (PVP eigenvalues):", {n: float('%.3g' % v) for n, v in spread.items()},
              " next_eig:", float('%.2g' % sec[0]['next_eig']), flush=True)
json.dump({k: {kk: (vv if kk != 'eig_by_N_and_K' else {str(a): {str(b): c for b, c in bb.items()} for a, bb in vv.items()})
               for kk, vv in v.items()} for k, v in res.items()},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "first_order_labels.json"), "w"), indent=1, default=str)
