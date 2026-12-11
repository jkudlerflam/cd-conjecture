"""Literal-ladder checks of effmodel_contacts against candidates/r2_mixing_contacts.bond.

(a) leg-exact: diagonalize each literal leg ring (sum of rank-one projectors) exactly, keep its kleg lowest states
    (kleg = size of the leading leg manifold), project every inter-leg operator (all are sums of A-op x B-op) into the
    product space, and compare the whole spectrum / r^k with the effective model, all contents. Error should be O(r).
(b) full literal ED of the ladder built from bond() (small rings), lowest levels / r^k vs the effective model.
usage: literal_check.py m L 'json pars'
"""
import sys, json, itertools
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'candidates'))
from r2_mixing_contacts import bond, order  # noqa: E402
from effmodel_contacts import legdata, build, compositions, LD  # noqa: E402

m = int(sys.argv[1]); L = int(sys.argv[2]); pars = json.loads(sys.argv[3])
q = {3: 3, 4: 1}[m]; t = LD.parameters(q)['t']; k = order(m)
eff = []
legs = legdata(L, q)
for N in range(0, 2 * (L // m) + 1):
    for c in compositions(N, m):
        B, H = build(L, q, c, pars, legs)
        if B:
            eff += list(np.linalg.eigvalsh(H.toarray()))
eff = np.sort(eff); kleg = len(legs[0])
print('m', m, 'L', L, 'pars', pars, 'effective levels', len(eff), 'kleg', kleg)

sp = np.array([[0, 0], [1, 0.]]); sm = sp.T; n1 = np.diag([0, 1.])


def site_op(o, j, nq):
    M = np.array([[1.]])
    for jj in range(nq - 1, -1, -1):
        M = np.kron(M, o if jj == j else np.eye(2))
    return M


def leg_ring(r):
    qq = float(np.tan(np.pi / m) ** 2)
    psi = np.array([qq * r * r, -r, r, 1.0]); P = np.outer(psi, psi)
    H = np.zeros((1 << L, 1 << L))
    for x in range(L):
        y = (x + 1) % L
        for s in range(1 << L):
            a, b = (s >> x) & 1, (s >> y) & 1
            base = s & ~((1 << x) | (1 << y))
            for row in range(4):
                v = P[row, 2 * a + b]
                if v:
                    H[base | ((row >> 1) << x) | ((row & 1) << y), s] += v
    return H


for r in (0.12, 0.06, 0.03):
    w, V = np.linalg.eigh(leg_ring(r))
    E = w[:kleg]; U = V[:, :kleg]
    proj = lambda o, j: U.T @ site_op(o, j, L) @ U
    Hp = np.kron(np.diag(E), np.eye(kleg)) + np.kron(np.eye(kleg), np.diag(E))
    I = np.eye(kleg); T = np.zeros_like(Hp)
    for x in range(L):
        y = (x + 1) % L
        nx, ny = proj(n1, x), proj(n1, y)
        T += pars.get('tau', 0) * (np.kron(proj(sp, x), proj(sm, x)) + np.kron(proj(sm, x), proj(sp, x)))
        T += -pars.get('mu', 0) * (np.kron(nx, I) + np.kron(I, nx)) + pars.get('W', 0) * np.kron(nx, nx)
        T += pars.get('Vp', 0) * np.kron(nx, ny) + pars.get('Vm', 0) * np.kron(ny, nx)
        # X: |B_x A_y><A_x B_y| + h.c. = (s-_A(x) s+_A(y)) x (s+_B(x) s-_B(y)) + h.c.
        XA = U.T @ site_op(sm, x, L) @ site_op(sp, y, L) @ U
        XB = U.T @ site_op(sp, x, L) @ site_op(sm, y, L) @ U
        T += pars.get('X', 0) * (np.kron(XA, XB) + np.kron(XA.T, XB.T))
    ev = np.sort(np.linalg.eigvalsh(Hp + r ** k * T))
    print(f'(a) r={r}: leg gap ratio {w[kleg-1]/w[kleg]:.2e}; max|E/r^{k} - eff| = {np.abs(ev / r**k - eff).max():.4f}'
          f' (eff bandwidth {eff.max()-eff.min():.2f})', flush=True)

if 2 * L <= 16:
    h = None
    for r in (0.15, 0.1):
        h = bond(m, r, **pars)
        nq = 2 * L; dim = 1 << nq
        rows, cols, vals = [], [], []
        # site x = qubits (A_x = bit 2x+1, B_x = bit 2x); state index s; local s_x = 2 nA + nB
        for s in range(dim):
            for x in range(L):
                y = (x + 1) % L
                sx = (s >> (2 * x)) & 3; sy = (s >> (2 * y)) & 3
                base = s & ~((3 << (2 * x)) | (3 << (2 * y)))
                col = 4 * sx + sy
                for row in np.nonzero(h[:, col])[0]:
                    rows.append(base | ((row >> 2) << (2 * x)) | ((row & 3) << (2 * y))); cols.append(s); vals.append(h[row, col])
        H = sparse.coo_matrix((vals, (rows, cols)), shape=(dim, dim)).tocsr()
        nlev = min(12, len(eff))
        ev = np.sort(eigsh(H, k=nlev + 2, which='SA', tol=1e-14)[0])[:nlev] if dim > 4096 else np.sort(np.linalg.eigvalsh(H.toarray()))[:nlev]
        print(f'(b) full literal ED r={r}: lowest/r^{k}', np.round(ev / r ** k, 3), '\n    eff lowest      ', np.round(eff[:nlev], 3), flush=True)
