"""Numerical probe (NOT part of the lower bound): is the illegal sector of the SYNC constructions gapped once a
diagonal penalty K' * #(r-windows that are not factors of any legal string) is added?
H = sum_i [ Gamma_i h'_{fields} Gamma_i  +  K' * Pi_i ],  h' = h - lambda_max(h).
Reports min illegal energy - E0_par(N) (or - E_open(floor(L/l)) when l does not divide L).
Usage: python3 gap_probe.py d L Kp seed
"""
import itertools, sys, json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from check_literal import DESIGNS, build_Q, parent


def legal_factors(W, r):
    l = len(W[0]); d = len(W)
    nw = (r + l - 1) // l + 1
    F = set()
    for seq in itertools.product(range(d), repeat=nw):
        s = ''.join(W[a] for a in seq)
        for phi in range(l):
            F.add(s[phi:phi + r])
    return F


def main(d, L, Kp, seed):
    _, r, o, W = [x for x in DESIGNS if x[0] == d][0]
    l = len(W[0])
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d))
    h = A + A.conj().T
    h = h - np.linalg.eigvalsh(h).max() * np.eye(d * d)
    Q = build_Q(W, r, o, h)
    F = legal_factors(W, r)
    n = 2 ** L
    rows, cols, vals = [], [], []
    diag = np.zeros(n)
    for x in range(n):
        s = format(x, '0%db' % L)
        for i in range(L):
            y = ''.join(s[(i + q) % L] for q in range(r))
            if y not in F:
                diag[x] += Kp
            if y in Q:
                for y2, c in Q[y].items():
                    lst = list(s)
                    for q in range(r):
                        lst[(i + q) % L] = y2[q]
                    rows.append(int(''.join(lst), 2)); cols.append(x); vals.append(c)
    H = sp.csr_matrix((vals, (rows, cols)), shape=(n, n)) + sp.diags(diag)
    # legal states (any alignment)
    legal = set()
    if L % l == 0:
        N = L // l
        for seq in itertools.product(range(d), repeat=N):
            s = ''.join(W[a] for a in seq)
            for j in range(l):
                legal.add(int(s[j:] + s[:j], 2))
    ill = np.array(sorted(set(range(n)) - legal))
    Hi = H[ill][:, ill]
    herm = abs(H - H.getH()).max()
    if Hi.shape[0] < 3000:
        emin = np.linalg.eigvalsh(Hi.toarray()).min()
    else:
        emin = sla.eigsh(Hi, k=1, which='SA')[0][0]
    if L % l == 0:
        N = L // l
        ref = np.linalg.eigvalsh(parent(h, d, N)).min() if N >= 2 else None
        refname = 'E0_par(N)'
    else:
        N = L // l
        # open chain of N sites
        ref = 0.0
        if N >= 2:
            I = np.eye(d); P = np.zeros((d ** N, d ** N), complex)
            for k in range(N - 1):
                M = np.eye(1)
                for op in [I] * k + [h] + [I] * (N - k - 2):
                    M = np.kron(M, op)
                P += M
            ref = np.linalg.eigvalsh(P).min()
        refname = 'E_open(floor(L/l))'
    return dict(d=d, r=r, l=l, L=L, Kp=Kp, seed=seed, herm_err=float(herm), min_illegal=float(emin), ref=float(ref),
                refname=refname, margin=float(emin - ref))


if __name__ == '__main__':
    d, L = int(sys.argv[1]), int(sys.argv[2]); Kp = float(sys.argv[3]); seed = int(sys.argv[4])
    print(json.dumps(main(d, L, Kp, seed)), flush=True)
