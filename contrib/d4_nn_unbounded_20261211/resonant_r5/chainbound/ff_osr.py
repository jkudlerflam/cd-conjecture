"""ff_osr.py -- quadratic Majorana chains: connected OSR of the Jordan-Wigner qudit bond equals rank(M), and
c = N_cross/4 <= rank(M)/2 = r_x/2 (README section 2).  Claude Opus 5.5 for Sal Pace, 2026-12-11.

H = (i/4) sum_j [gamma_j^T A gamma_j + 2 gamma_j^T M gamma_{j+1}]  (2N Majoranas per site, A real antisym, M real)
Bloch: h(k) = i(A + M e^{ik} - M^T e^{-ik}); N_cross = zeros of det h(k) on the unit circle, with multiplicity,
found as unit-modulus roots of the quadratic eigenproblem (M z^2 + A z - M^T) v = 0.
Run: python ff_osr.py   (~20 s)
"""
import numpy as np
from osr import r_conn, r_min, kron, X, Y, Z, I2

rng = np.random.default_rng(3)


def jw_majoranas(N):
    g = []
    for k in range(N):
        pre = [Z] * k; post = [I2] * (N - k - 1)
        g.append(kron(*(pre + [X] + post)))
        g.append(kron(*(pre + [Y] + post)))
    return g, kron(*([Z] * N))


def qudit_bond(A, M):
    N = A.shape[0] // 2
    g, P = jw_majoranas(N)
    d = 2 ** N
    h = np.zeros((d * d, d * d), complex)
    for a in range(2 * N):
        for b in range(2 * N):
            if M[a, b] != 0:
                h += 0.5j * M[a, b] * np.kron(g[a] @ P, g[b])       # gamma_a(j) gamma_b(j+1) = (g_a P) (x) g_b
            if A[a, b] != 0:
                h += 0.25j * A[a, b] * np.kron(g[a] @ g[b], np.eye(d))
    return h, d


def n_cross(A, M, tol=1e-6):
    n = A.shape[0]
    # linearise (M z^2 + A z - M^T) v = 0 :  [0 I; M^T -A] w = z [I 0; 0 M] w
    Zm = np.zeros((n, n)); I = np.eye(n)
    L = np.block([[Zm, I], [M.T, -A]])
    R = np.block([[I, Zm], [Zm, M]])
    import scipy.linalg as sl
    z = sl.eig(L, R, right=False)
    z = z[np.isfinite(z)]
    return int(np.sum(np.abs(np.abs(z) - 1) < tol))


def rand_rank(n, r):
    return rng.normal(size=(n, r)) @ rng.normal(size=(r, n))


if __name__ == '__main__':
    print("1. connected OSR of the JW qudit bond vs rank(M):")
    for N in (1, 2, 3):
        for r in range(1, 2 * N + 1):
            Aa = rng.normal(size=(2 * N, 2 * N)); Aa = Aa - Aa.T
            M = rand_rank(2 * N, r)
            h, d = qudit_bond(Aa, M)
            assert np.allclose(h, h.conj().T)
            print(f"   N={N} (d={d}) rank M={r}: r_x={r_conn(h, d)}  r_min={r_min(h, d)}")
    print("2. c = N_cross/4 vs rank(M)/2 over random chains (A scaled by a, to scan gapped/gapless):")
    for N in (1, 2, 3, 4):
        for r in range(1, 2 * N + 1):
            best = 0
            for trial in range(400):
                Aa = rng.normal(size=(2 * N, 2 * N)); Aa = (Aa - Aa.T) * rng.uniform(0, 2)
                M = rand_rank(2 * N, r)
                best = max(best, n_cross(Aa, M))
            # structured saturating example: (r-N)_+ XX chains (rank 2, c = 1) + Ising chains (rank 1, c = 1/2)
            As = np.zeros((2 * N, 2 * N)); Ms = np.zeros((2 * N, 2 * N))
            nxx = max(0, r - N); nis = r - 2 * nxx; p = 0
            for k in range(nxx):
                Ms[p, p + 1] = 1.0; Ms[p + 1, p] = -1.0; p += 2
            for k in range(nis):
                As[p, p + 1] = 1.0; As[p + 1, p] = -1.0; Ms[p + 1, p] = 1.0; p += 2
            assert np.linalg.matrix_rank(Ms) == r
            sat = n_cross(As, Ms)
            print(f"   N={N} rank={r}: max c over random = {best / 4:.2f}, structured = {sat / 4:.2f}, bound r/2 = {r / 2}")
            assert best <= 2 * r and sat <= 2 * r
    print("bound holds in all samples")
