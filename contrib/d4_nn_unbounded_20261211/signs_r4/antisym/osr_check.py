"""Window / operator-Schmidt-rank lemma, numerical check on literal d = 4 chains.

Two word objects x, y (letters {1,2}, length s, n = 2^s labels each) sit at fixed positions on an open d = 4 chain,
separated by g background sites (state 0), with one padding site at each end.
H = Q + lam * sum_bonds v, Q = 1 - P, P = product projector (object sites in {1,2}, other sites 0).
v: one real symmetric 16x16 bond (translation invariant), 'gen' = random, 'stoq' = off-diagonals <= 0.
The exact effective Hamiltonian on the n^2-dim P space is obtained (des Cloizeaux) from the n^2 lowest eigenstates.
We realign H_eff[(c,d),(a,b)] -> R[(c,a),(d,b)] (operator Schmidt decomposition across x|y) and record its singular
values at several lam, after projecting out the one-object parts A(x) x 1, 1 x B(y)
(vec(1) on either side), so only genuinely two-object operators remain. A singular value scaling as lam^k appears at order k. Lemma prediction: the full swap of the
two labels (operator Schmidt rank n^2) needs an effective term whose window covers both words, i.e. order
k >= 2s + g - 1 here (a connected order-k term covers <= k+1 sites).

Usage: python3 osr_check.py s g kind seed   -> prints a table, writes data_osr_s{s}_g{g}_{kind}_{seed}.json
"""
import sys, json, itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

def bond_op(v, L, i):
    return sp.kron(sp.kron(sp.identity(4**i, format='csr'), sp.csr_matrix(v)),
                   sp.identity(4**(L - i - 2), format='csr'), format='csr')

def main(s, g, kind, seed, lams=(0.005, 0.01, 0.02)):
    lams = tuple(float(x) for x in sys.argv[5].split(',')) if len(sys.argv) > 5 else lams
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(16, 16)); v = (v + v.T) / 2
    if kind == 'stoq':
        off = ~np.eye(16, dtype=bool); v[off] = -np.abs(v[off]); v = (v + v.T) / 2
    L = 2 * s + g + 2
    objx = list(range(1, 1 + s)); objy = list(range(1 + s + g, 1 + 2 * s + g))
    n = 2 ** s
    # P basis states
    words = list(itertools.product([1, 2], repeat=s))
    def idx(cfg):
        r = 0
        for c in cfg: r = 4 * r + c
        return r
    pidx = []
    for a in words:
        for b in words:
            cfg = [0] * L
            for k, site in enumerate(objx): cfg[site] = a[k]
            for k, site in enumerate(objy): cfg[site] = b[k]
            pidx.append(idx(cfg))
    N = 4 ** L
    diagQ = np.ones(N); diagQ[pidx] = 0.0
    V = sum(bond_op(v, L, i) for i in range(L - 1))
    out = {'s': s, 'g': g, 'kind': kind, 'seed': seed, 'L': L, 'n': n, 'lams': list(lams), 'sv': [], 'swap_coef': []}
    for lam in lams:
        H = sp.diags(diagQ) + lam * V
        m = n * n
        v0 = np.zeros(N); v0[pidx] = 1.0
        E, U = sla.eigsh(H, k=m + 2, which='SA', tol=1e-13, v0=v0 + 1e-3 * rng.normal(size=N))
        o = np.argsort(E); E = E[o][:m]; U = U[:, o][:, :m]
        assert E.max() < 0.5, E
        A = U[pidx, :]                     # P-components, m x m
        G = A @ A.T
        w, Z = np.linalg.eigh(G)
        Gm12 = Z @ np.diag(w ** -0.5) @ Z.T
        Heff = Gm12 @ A @ np.diag(E) @ A.T @ Gm12
        Heff = (Heff + Heff.T) / 2
        T = Heff.reshape(n, n, n, n)       # [c,d,a,b]
        R = T.transpose(0, 2, 1, 3).reshape(n * n, n * n)  # [(c,a),(d,b)]
        u = np.eye(n).reshape(-1) / np.sqrt(n)        # vec(identity)
        Pc = np.eye(n * n) - np.outer(u, u)
        sv = np.linalg.svd(Pc @ R @ Pc, compute_uv=False)  # connected (two-object) part only
        Pm = np.zeros((m, m))
        for a in range(n):
            for b in range(n): Pm[b * n + a, a * n + b] = 1
        # coefficient of P after removing identity: beta = (tr HP - tr H tr P / m) / (tr P^2 - tr P^2 / m)
        beta = (np.trace(Heff @ Pm) - np.trace(Heff) * n / m) / (m - n * n / m)
        out['sv'].append(sv.tolist()); out['swap_coef'].append(float(beta))
        off = Heff - np.diag(np.diag(Heff)); out.setdefault('max_offdiag', []).append(float(off.max()))
    sv = np.array(out['sv'])
    expo = np.log(sv[1:] / sv[:-1]) / np.log(np.array(lams[1:]) / np.array(lams[:-1]))[:, None]
    out['exponents'] = expo.tolist()
    print(f"s={s} g={g} kind={kind} seed={seed} L={L} n={n}; predicted full-swap order >= {2*s+g-1}")
    print(" i   sv(lam_min)     exponent(s)")
    for i in range(sv.shape[1]):
        print(f"{i:2d}  {sv[0,i]:.3e}   " + " ".join(f"{e:5.2f}" for e in expo[:, i]))
    print("swap coefficient beta(lam):", ["%.3e" % b for b in out['swap_coef']])
    print("max off-diagonal entry of H_eff(lam):", ["%.3e" % b for b in out['max_offdiag']])
    json.dump(out, open(f"data_osr_s{s}_g{g}_{kind}_{seed}.json", 'w'), indent=1)

if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]))
