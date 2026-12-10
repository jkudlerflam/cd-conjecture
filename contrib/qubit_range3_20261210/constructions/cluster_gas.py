"""Route (b) test: the unique off-diagonal range-3 qubit dynamics that conserves N1 (#ones) and N01 (#clusters),
K = sum_i (s+_i s-_{i+1} + h.c.) (Z_{i-1} + Z_{i+2})/2   [range 3: each monomial on 3 consecutive qubits],
optionally plus diagonal range-3 terms.  Exact ED on rings; we record the ground degeneracy and its growth with L,
which diagnoses frozen labels (exponential degeneracy) versus a conformal liquid."""
import json, sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

def build(L, N1, V2=0.0, V3=0.0, t=1.0):
    from itertools import combinations
    st = [sum(1 << j for j in c) for c in combinations(range(L), N1)]
    index = {s: k for k, s in enumerate(st)}
    bit = lambda s, j: (s >> (j % L)) & 1
    R, C, D = [], [], []
    diag = np.zeros(len(st))
    n01 = np.zeros(len(st), int)
    for k, s in enumerate(st):
        for i in range(L):
            a, b = bit(s, i), bit(s, i + 1)
            n01[k] += (1 - a) * b
            diag[k] += V2 * a * bit(s, i + 2) + V3 * a * b * bit(s, i + 2)
            if a != b:
                amp = ((1 - 2 * bit(s, i - 1)) + (1 - 2 * bit(s, i + 2))) / 2
                if amp:
                    s2 = s ^ (1 << i) ^ (1 << ((i + 1) % L))
                    R.append(index[s2]); C.append(k); D.append(-t * amp)
    H = sp.csr_matrix((D, (R, C)), shape=(len(st), len(st))) + sp.diags(diag)
    return H, n01

def check_conservation(H, n01):
    Hc = H.tocoo()
    return bool(np.all(n01[Hc.row] == n01[Hc.col]))

if __name__ == '__main__':
    out = []
    for L in (8, 10, 12, 14, 16, 18):
        for N1 in sorted({L // 2, L // 3}):
            H, n01 = build(L, N1)
            assert check_conservation(H, n01)
            assert abs(H - H.T).max() < 1e-12
            best = None
            for c in np.unique(n01):
                idx = np.where(n01 == c)[0]
                Hs = H[idx][:, idx]
                if len(idx) <= 400: ev = np.linalg.eigvalsh(Hs.toarray())[:6]
                else: ev = np.sort(sla.eigsh(Hs, k=6, which='SA', return_eigenvectors=False))
                out.append(dict(L=L, N1=N1, N01=int(c), dim=len(idx), E=[float(x) for x in ev]))
            rows = [r for r in out if r['L'] == L and r['N1'] == N1]
            E0 = min(r['E'][0] for r in rows)
            deg = sum(sum(1 for e in r['E'] if abs(e - E0) < 1e-8) for r in rows)
            gs = [r['N01'] for r in rows if abs(r['E'][0] - E0) < 1e-8]
            print(f'L={L} N1={N1}: E0={E0:.6f}, E0/L={E0/L:.5f}, ground sectors N01={gs}, deg(>=, capped 6/sector)={deg}', flush=True)
    json.dump(out, open('cluster_gas.json', 'w'), indent=0)
