"""Checks for candidates/r5_pass_lanes.py using only the literal 16x16 bond.
(1) first-order (P V P) move graph on open ladders: does an isolated run translate? do two runs at gap 1 / 2
    exchange content? (Krylov component of the classical face, resonant moves only)
(2) literal ED vs first-order effective model: open chain L, fixed particle number; eigenvalues of the literal
    H near the face energy E0 vs E0 + eig(P V P); error vs t (expect ~ t^2).
Usage: python lanes_checks.py > log_lanes_checks.txt"""
import sys, itertools
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
sys.path.insert(0, '../../candidates')
from r5_pass_lanes import bond

NP = [0, 1, 1, 2]


def basis(L, N):
    return [c for c in itertools.product(range(4), repeat=L) if sum(NP[x] for x in c) == N]


def build(h, L, B):
    idx = {c: i for i, c in enumerate(B)}
    rows, cols, vals = [], [], []
    for i, c in enumerate(B):
        for x in range(L - 1):
            a = 4 * c[x] + c[x + 1]
            for b in np.nonzero(h[:, a])[0]:
                n = list(c); n[x], n[x + 1] = divmod(int(b), 4)
                j = idx[tuple(n)]
                rows.append(j); cols.append(i); vals.append(h[b, a])
    return coo_matrix((vals, (rows, cols)), shape=(len(B), len(B))).tocsr()


def runs(c):
    R = []; cur = 0
    for x in list(c) + [0]:
        if x: cur += NP[x]
        elif cur: R.append(cur); cur = 0
    return R


def first_order_component(cfg, J=1.0, U=20.0, s=-1):
    h0 = bond(J=J, t=0, tperp=0, tdiag=0, U=U, s=s)
    v = bond(J=0, t=1, tperp=1, tdiag=1, U=0, s=s)
    L = len(cfg)
    def E(c): return sum(h0[4 * c[x] + c[x + 1], 4 * c[x] + c[x + 1]] for x in range(L - 1))
    E0 = E(cfg); seen = {cfg}; st = [cfg]
    while st:
        c = st.pop()
        for x in range(L - 1):
            a = 4 * c[x] + c[x + 1]
            for b in np.nonzero(v[:, a])[0]:
                n = list(c); n[x], n[x + 1] = divmod(int(b), 4); n = tuple(n)
                if n not in seen and abs(E(n) - E0) < 1e-9:
                    seen.add(n); st.append(n)
    return seen, E0


def cfg_runs(blocks, L):
    c = [0] * L
    for (start, k) in blocks:
        for j in range(k): c[start + j] = 1
    return tuple(c)


if __name__ == '__main__':
    print('# (1) first-order move graph (resonant moves of the classical face)')
    for k in (2, 3, 4):
        L = k + 6
        comp, E0 = first_order_component(cfg_runs([(2, k)], L))
        trans = cfg_runs([(3, k)], L) in comp
        print(f'isolated run k={k}: component size {len(comp)} (= 2^k lane words: {2 ** k}), contains translate: {trans}')
    for (a, b, g) in [(2, 3, 1), (2, 3, 2), (3, 3, 1), (2, 4, 1)]:
        L = a + b + g + 4
        comp, E0 = first_order_component(cfg_runs([(2, a), (2 + a + g, b)], L))
        R = sorted({tuple(runs(c)) for c in comp})
        print(f'runs ({a},{b}) gap {g}: component size {len(comp)}, run-content sequences reachable: {R}')
    print('\n# (2) literal ED vs E0 + t * eig(PVP), open chain, J = 1, U = 20, t = tperp = tdiag')
    L, N = 7, 4
    start = cfg_runs([(0, 2), (3, 2)], L)  # runs (2,2) at gap 1: content transfer sector
    comp, E0 = first_order_component(start)
    # PVP on the full degenerate face manifold at E0 within this N (all components)
    B = basis(L, N)
    h0 = bond(t=0, tperp=0, tdiag=0)
    v = bond(J=0, t=1, tperp=1, tdiag=1, U=0)
    H0 = build(h0, L, B).diagonal()
    P = [i for i, c in enumerate(B) if abs(H0[i] - E0) < 1e-9]
    Vm = build(v, L, B).toarray()
    eff = np.sort(np.linalg.eigvalsh(Vm[np.ix_(P, P)]))
    print(f'L={L} N={N}: face energy E0={E0}, manifold dim {len(P)}')
    for t in (0.04, 0.02, 0.01, 0.005):
        H = build(bond(t=t, tperp=t, tdiag=t), L, B)
        ev = np.linalg.eigvalsh(H.toarray())
        ev = ev[np.abs(ev - E0) < 0.5]
        assert len(ev) == len(P), (len(ev), len(P))
        err = np.max(np.abs(ev - (E0 + t * eff[:len(ev)])))
        print(f't={t}: max |E_lit - (E0 + t eig PVP)| over the {len(ev)} face levels = {err:.3e}   err/t^2 = {err / t ** 2:.3f}', flush=True)
