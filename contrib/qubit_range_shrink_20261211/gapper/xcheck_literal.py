"""Independent, deliberately naive re-implementation (strings, dict-of-keys, full spectrum) of literal.py for small L.
Usage: python3 xcheck_literal.py NAME rp L seed kappa
Builds every window term as written in README (gate from the word table, penalty from factor list), the full H on 2^L,
and diagonalises H restricted to the complement of the legal strings (dense if 2^L <= 4096, else eigsh).
"""
import itertools, sys, json
import numpy as np
import scipy.sparse as sp, scipy.sparse.linalg as sla
from designs import DESIGNS

name, rp, L, seed, kappa = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
Dz = DESIGNS[name]; W, l, nd, rd, d = Dz['W'], Dz['l'], Dz['nd'], Dz['rd'], Dz['d']
rng = np.random.default_rng(seed)
A = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d))
h = A + A.conj().T
ev = np.linalg.eigvalsh(h); Delta = ev[-1] - ev[0]; hp = h - ev[-1] * np.eye(d * d)
Lam = kappa * Delta
gate = {W[a] + W[b][:nd]: (a, b) for a in range(d) for b in range(d)}
fac = set()
for seq in itertools.product(range(d), repeat=rp // l + 2):
    s = ''.join(W[a] for a in seq)
    fac.update(s[p:p + rp] for p in range(l))
n = 2 ** L
H = sp.dok_matrix((n, n), dtype=complex)
for x in range(n):
    s = format(x, '0%db' % L)
    for i in range(L):
        if ''.join(s[(i + q) % L] for q in range(rp)) not in fac:
            H[x, x] += Lam
        y = ''.join(s[(i + q) % L] for q in range(rd))
        if y in gate:
            a, b = gate[y]
            for a2 in range(d):
                for b2 in range(d):
                    y2 = W[a2] + W[b2][:nd]
                    t = list(s)
                    for q in range(rd):
                        t[(i + q) % L] = y2[q]
                    H[int(''.join(t), 2), x] += hp[a2 * d + b2, a * d + b]
H = H.tocsr()
legal = set()
if L % l == 0:
    for seq in itertools.product(range(d), repeat=L // l):
        s = ''.join(W[a] for a in seq)
        legal.update(int(s[j:] + s[:j], 2) for j in range(l))
ill = np.array(sorted(set(range(n)) - legal))
Hi = H[ill][:, ill]
if len(ill) <= 4096:
    emin = np.linalg.eigvalsh(Hi.toarray())[0]
else:
    emin = sla.eigsh(Hi, k=1, which='SA', tol=1e-10, ncv=60, maxiter=100000)[0][0]
N = L // l
def chain(N, ring):
    M = np.zeros((d ** N, d ** N), complex)
    for k in range(N - 1):
        M += np.kron(np.kron(np.eye(d ** k), hp), np.eye(d ** (N - k - 2)))
    return M
if L % l == 0:
    # ring: add closing bond by permuting sites cyclically
    M = chain(N, False)
    Pm = np.zeros((d ** N, d ** N))
    idx = np.array(list(itertools.product(range(d), repeat=N)))
    rolled = np.roll(idx, 1, axis=1)
    Pm[np.ravel_multi_index(rolled.T, (d,) * N), np.arange(d ** N)] = 1
    B0 = np.kron(hp, np.eye(d ** (N - 2)))  # bond (0,1)
    # bond (N-1, 0) = U^dag B0 U with U shifting site k -> k+1
    ring = M + Pm.T @ B0 @ Pm if N > 2 else M  # bond (N-1, 0); N = 2 handled below
    if N == 2:
        sw = np.zeros((d * d, d * d))
        for a in range(d):
            for b in range(d):
                sw[b * d + a, a * d + b] = 1
        ring = hp + sw @ hp @ sw
    E0 = np.linalg.eigvalsh(ring)[0]
    # legal sector spectrum
    li = np.array(sorted(legal))
    el = np.sort(np.linalg.eigvalsh(H[li][:, li].toarray()))
    lerr = float(np.abs(el - np.sort(np.repeat(np.linalg.eigvalsh(ring), l))).max())
    leak = float(abs(H[ill][:, li]).max())
else:
    E0 = np.linalg.eigvalsh(chain(N, False))[0] if N >= 2 else 0.0
    lerr = None; leak = None
print(json.dumps(dict(design=name, rp=rp, L=L, seed=seed, kappa=kappa, min_illegal=float(emin), ref=float(E0),
                      margin_over_Delta=float((emin - E0) / Delta), legal_spec_err=lerr, leak=leak)), flush=True)
