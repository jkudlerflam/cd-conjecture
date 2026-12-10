"""Full linear commutant (all real combinations of the 64 three-site Pauli strings, translation-summed)
conserving sets of global diagonal charges; reports rank of the off-diagonal part. Exact, ring L (default 8)."""
import sys, json
import numpy as np
import markers as M
from charges import charge

L = M.L
def analyse_charges(names):
    Q = [charge(M.bits, c, L) for c in names]
    cols = []
    for (R, C, V) in M.mats:
        bad = np.zeros(len(R), bool)
        for q in Q: bad |= q[R] != q[C]
        cols.append((R[bad], C[bad], V[bad]))
    keys = {}
    for R, C, V in cols:
        for r, c in zip(R, C): keys.setdefault((int(r), int(c)), len(keys))
    A = np.zeros((max(len(keys), 1), 64), complex)
    for si, (R, C, V) in enumerate(cols):
        for r, c, v in zip(R, C, V): A[keys[(int(r), int(c))], si] += v
    A = np.vstack([A.real, A.imag])
    u, s, vh = np.linalg.svd(A); rank = int((s > 1e-9).sum()); null = vh[rank:]
    # off-diagonal rank: build dense off-diagonal matrices for each null vector (N=2^L small)
    N = 2 ** L
    offs = []
    for a in null:
        H = np.zeros((N, N), complex)
        for si, (R, C, V) in enumerate(M.mats):
            if abs(a[si]) > 1e-12: np.add.at(H, (R, C), a[si] * V)
        np.fill_diagonal(H, 0); offs.append(H.ravel())
    return int((np.linalg.svd(np.array(offs), compute_uv=False) > 1e-8).sum()) if offs else 0

if __name__ == '__main__':
    sets = [['N1'], ['N1', 'N01'], ['N1', 'N11'], ['N1', 'N1_1'], ['N1', 'N101'], ['Nmod2_0', 'Nmod2_1'],
            ['Nmod2_0', 'Nmod2_1', 'N01'], ['Nmod2_0', 'Nmod2_1', 'N11'], ['N01'], ['N11'],
            ['Nmod4_0', 'Nmod4_1', 'Nmod4_2', 'Nmod4_3']]
    out = {}
    for s in sets:
        r = analyse_charges(s); out['+'.join(s)] = r; print(s, 'off-diagonal rank', r, flush=True)
    json.dump({'L': L, 'offdiag_rank': out}, open(f'charges_full_L{L}.json', 'w'), indent=1)
