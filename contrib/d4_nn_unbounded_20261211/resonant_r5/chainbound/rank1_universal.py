"""rank1_universal.py -- every NN bond on C^m is the exact second-order effective bond of a chain whose
UV bond has connected operator Schmidt rank 1:   h_UV = lam * A (x) B + H0 (x) 1.
resonant_r5/chainbound (README section 3), Claude Opus 5.5 for Sal Pace, 2026-12-11.

Construction (README 3.1):
  site = C^m (low, energy 0)  +  E_A (shells s, energy D_s)  +  E_B (shells t, energy D'_t),  A, B Hermitian,
  A only connects low <-> E_A, B only connects low <-> E_B.  Second order (exact, no 3-site terms):
     h_eff = -lam^2 sum_{s,t} C_st X_s (x) Y_t ,  C_st = 1/(D_s + D'_t),  X_s = P A Pi_s A P,  Y_t = P B Pi_t B P.
  Choose X_s = |u_s><u_s| (rank-one frame, traceless parts invertible matrix Xh), and the traceless parts of Y from
  Yh^T = -C^{-1} Xh^{-1} K; Y_t = Yh_t - lmin(Yh_t) 1 >= 0.  Then the connected part of h_eff is lam^2 K exactly.
  One-site parts are cancelled by an O(lam^2) on-site counterterm in the low block of H0.

Checks (exact Bloch / des Cloizeaux effective Hamiltonian from full diagonalisation):
  * 2 sites: || H_eff/lam^2 - (K-bond + one-site + const) || -> 0 as lam^2;
  * 3 sites: no 3-site term at order lam^2 (residual ~ lam^2 relative);
  * OSR of the UV bond: r_x = 1, r_min = 2.
Run: python rank1_universal.py [m ...]   (m = 2, 3 take a few seconds; m = 4 ~ 1 min)
"""
import numpy as np
import sys
from osr import r_conn, r_min, r_full, realign

rng = np.random.default_rng(7)


def herm_basis(m):
    """orthonormal traceless Hermitian basis T_mu, tr(T_mu T_nu) = delta"""
    B = []
    for a in range(m):
        for b in range(a + 1, m):
            E = np.zeros((m, m), complex); E[a, b] = E[b, a] = 1 / np.sqrt(2); B.append(E)
            E = np.zeros((m, m), complex); E[a, b] = -1j / np.sqrt(2); E[b, a] = 1j / np.sqrt(2); B.append(E)
    for k in range(1, m):
        D = np.zeros(m); D[:k] = 1; D[k] = -k
        B.append(np.diag(D / np.sqrt(k * (k + 1))).astype(complex))
    return B


def coeffs(O, T):
    return np.array([np.trace(t @ O).real for t in T])


def swap_K(m):
    return np.eye(m * m - 1)


def psd_factor(Ops, energies, offset, m):
    cols = []
    for e, O in zip(energies, Ops):
        w, V = np.linalg.eigh(O)
        for k in range(m):
            if w[k] > 1e-10 * max(1, w[-1]):
                cols.append((e, np.sqrt(w[k]) * V[:, k]))
    return cols


def build(m, K=None, seed=1, q=2.0):
    """Balanced construction (README 3.1): traceless parts Xh = C^{-1/2} Q, Yh = -C^{-1/2} Q K, with Q a random
    orthogonal matrix; X_s, Y_t = traceless part - lmin * 1 (PSD, rank <= m-1).  Shell energies geometric
    (ratio q) so the Cauchy matrix C_st = 1/(D_s + D'_t) is invertible and moderately conditioned."""
    rs = np.random.default_rng(seed)
    T = herm_basis(m)
    S = m * m - 1
    if K is None:
        K = swap_K(m)
    D = q ** np.arange(S)
    Dp = q ** (np.arange(S) + 0.5)
    C = 1.0 / (D[:, None] + Dp[None, :])
    w, V = np.linalg.eigh((C + C.T) / 2) if False else (None, None)
    # C is not symmetric; use C = L R with L = C^{1/2}-like via SVD: C = U s Vt -> Xh^T = (U s^{1/2})^{-T}... 
    U_, s_, Vt_ = np.linalg.svd(C)
    Q, _ = np.linalg.qr(rs.normal(size=(S, S)))
    # need Xh^T C Yh = -K.  Take Xh = U s^{-1/2} Q  (so Xh^T = Q^T s^{-1/2} U^T), Yh = -Vt^T s^{-1/2} Q K
    Xh = U_ @ np.diag(s_ ** -0.5) @ Q
    Yh = -Vt_.T @ np.diag(s_ ** -0.5) @ Q @ K
    assert np.allclose(Xh.T @ C @ Yh, -K, atol=1e-8 * max(1, np.abs(K).max()))
    Xs, Ys = [], []
    for s in range(S):
        Xt = sum(Xh[s, mu] * T[mu] for mu in range(S)); Xs.append(Xt - np.linalg.eigvalsh(Xt)[0] * np.eye(m))
        Yt = sum(Yh[s, mu] * T[mu] for mu in range(S)); Ys.append(Yt - np.linalg.eigvalsh(Yt)[0] * np.eye(m))
    colsA = psd_factor(Xs, D, 0, m)
    colsB = psd_factor(Ys, Dp, 0, m)
    nA, nB = len(colsA), len(colsB)
    n = m + nA + nB
    A = np.zeros((n, n), complex); B = np.zeros((n, n), complex); H0 = np.zeros((n, n), complex)
    for i, (e, v) in enumerate(colsA):
        idx = m + i
        A[idx, :m] = v.conj(); A[:m, idx] = v; H0[idx, idx] = e
    for i, (e, v) in enumerate(colsB):
        idx = m + nA + i
        B[idx, :m] = v.conj(); B[:m, idx] = v; H0[idx, idx] = e
    # balance norms of A and B (A -> a A, B -> B / a leaves A(x)B unchanged)
    a = np.sqrt(np.linalg.norm(B, 2) / np.linalg.norm(A, 2)); A *= a; B /= a
    h2 = -sum(C[s, t] * np.kron(Xs[s], Ys[t]) for s in range(S) for t in range(S))
    Tm = h2.reshape(m, m, m, m)
    aa = np.einsum('ibjb->ij', Tm) / m; bb = np.einsum('aiaj->ij', Tm) / m
    tot = aa + bb; tot -= np.trace(tot) / m * np.eye(m)
    return dict(m=m, n=n, A=A, B=B, H0=H0, h2=h2, onsite2=tot, K=K, T=T, nA=nA, nB=nB, D=D, Dp=Dp)


def uv_bond(M, lam, counter=True):
    n, m = M['n'], M['m']
    H0 = M['H0'].copy()
    if counter:
        H0[:m, :m] -= lam ** 2 * M['onsite2']
    return lam * np.kron(M['A'], M['B']) + np.kron(H0, np.eye(n))


def chain_H(M, lam, L, counter=True):
    n = M['n']
    hb = lam * np.kron(M['A'], M['B'])
    H0 = M['H0'].copy()
    if counter:
        H0[:M['m'], :M['m']] -= lam ** 2 * M['onsite2']
    H = 0
    for j in range(L):
        H = H + np.kron(np.kron(np.eye(n ** j), H0), np.eye(n ** (L - 1 - j)))
    for j in range(L - 1):
        H = H + np.kron(np.kron(np.eye(n ** j), hb), np.eye(n ** (L - 2 - j)))
    return H


def heff(M, lam, L):
    """des Cloizeaux effective Hamiltonian on the low space (open chain of L sites, no counterterm)"""
    m, n = M['m'], M['n']
    H = chain_H(M, lam, L, counter=False)
    E, V = np.linalg.eigh(H)
    low = np.array([all((idx // n ** (L - 1 - k)) % n < m for k in range(L)) for idx in range(n ** L)])
    W = V[low][:, :m ** L]            # overlaps <low basis | eigvecs>
    O = W                              # (m^L x m^L)
    G = O @ O.conj().T
    w, U = np.linalg.eigh(G)
    Gm = U @ np.diag(w ** -0.5) @ U.conj().T
    return Gm @ O @ np.diag(E[:m ** L]) @ O.conj().T @ Gm


def connected(h, d):
    R = realign(h, d)
    u = np.eye(d).reshape(-1) / np.sqrt(d)
    P = np.eye(d * d) - np.outer(u, u)
    return P @ R @ P


if __name__ == '__main__':
    ms = [int(x) for x in sys.argv[1:]] or [2, 3]
    for m in ms:
        M = build(m)
        n = M['n']
        K = M['K']
        target = sum(K[mu, nu] * np.kron(M['T'][mu], M['T'][nu]) for mu in range(m * m - 1) for nu in range(m * m - 1))
        print(f"m={m}: site dim n={n} (low {m}, E_A {M['nA']}, E_B {M['nB']})")
        hb = uv_bond(M, 0.1)
        print(f"  UV bond OSR: r_full={r_full(hb, n)}  r_x={r_conn(hb, n)}  r_min={r_min(hb, n)}")
        print(f"  predicted second-order connected part == K-bond: "
              f"{np.abs(connected(M['h2'], m) - connected(target, m)).max():.2e}")
        print(f"  effective (swap) bond OSR: r_x={r_conn(target, m)}")
        lam0 = 1.0 / (np.linalg.norm(M['A'], 2) * np.linalg.norm(M['B'], 2))
        print(f"  ||A||=||B||={np.linalg.norm(M['A'], 2):.3g}, shells D in [{M['D'].min():.3g},{M['D'].max():.3g}], "
              f"lam0=1/(||A|| ||B||)={lam0:.3g}")
        if n ** 2 <= 2500:
            for lam in (0.2 * lam0, 0.1 * lam0, 0.05 * lam0):
                He = heff(M, lam, 2) / lam ** 2
                err = np.abs(connected(He, m) - connected(target, m)).max()
                print(f"  2-site exact H_eff/lam^2 vs K-bond (connected part): lam={lam:.3g}: max dev {err:.2e}")
        if n ** 3 <= 4000:
            for lam in (0.2 * lam0, 0.1 * lam0):
                He3 = heff(M, lam, 3) / lam ** 2
                He2 = heff(M, lam, 2) / lam ** 2
                pred = np.kron(He2, np.eye(m)) + np.kron(np.eye(m), He2)
                # remove constant: compare traceless parts
                diff = He3 - pred
                diff -= np.trace(diff) / m ** 3 * np.eye(m ** 3)
                print(f"  3-site: H_eff - (h_12 + h_23) at lam={lam:.3g}: max {np.abs(diff).max():.2e} (one extra "
                      f"one-site middle term expected = 0 at O(lam^2))")
