"""Free logical model: exact ground-state interval entropy on a ring of N cells (correlation-matrix method).

P(k) (projector on negative-energy Bloch states of h(k), in mpmath at dps digits) at k = 2 pi m / N,
C(r) by FFT, entropy S(l) of l consecutive cells (all n orbitals), chord-length fits.
Usage: python3 free.py MEMBER N DPS LMAX  (MEMBER = wall2..wall10, coef2, chiral11, dyadic11, controlF:<k1,k2,...>)
Writes free_<member>_N<N>.json with S(l) and windowed slopes c_eff.
"""
import json, sys, time
import numpy as np
import mpmath as mp
from scipy.linalg import eigvalsh
from members import wall, coefficient_n2, chiral, dyadic_n11
from bands import mp_member, h_of_k


def projectors_member(m, N, dps):
    mp.mp.dps = dps
    n = m["n"]
    T, M = mp_member(m)
    real = m["chi"] == 0
    P = np.zeros((N, n, n), complex)
    ms = range(N//2 + 1) if real else range(N)
    for j in ms:
        E, Q = mp.eighe(h_of_k(T, M, 2*mp.pi*j/N))
        Qn = np.array(Q.tolist(), dtype=complex)
        neg = [i for i in range(n) if E[i] < 0]
        P[j] = Qn[:, neg] @ Qn[:, neg].conj().T
        if real and 0 < j < N - j:
            P[N-j] = P[j].conj()
    return P


def projectors_control(kfs, N):
    """F decoupled nearest-neighbour chains, eps_a(k) = cos(k_a) - cos(k): Fermi points +-k_a."""
    F = len(kfs)
    k = 2*np.pi*np.arange(N)/N
    P = np.zeros((N, F, F), complex)
    for a, kf in enumerate(kfs):
        P[:, a, a] = (np.cos(kf) - np.cos(k) < 0)
    return P


def entropies_lanczos(P, ls, kmax=int(__import__("os").environ.get("KMAX", 400)), thr=1e-13):
    """S(l) from the nontrivial eigenvalues of C(1-C) only, with FFT block-Toeplitz matvecs (ARPACK)."""
    from scipy.sparse.linalg import LinearOperator, eigsh
    N, n, _ = P.shape
    Cr = np.fft.fft(P, axis=0) / N
    out = []
    for l in ls:
        if l*n <= 1500:
            out.append(entropies(P, [l])[0]); continue
        L2 = 2*l
        K = np.zeros((L2, n, n), complex)
        K[:l] = Cr[:l]
        K[L2-l+1:] = Cr[N-l+1:]
        Kf = np.fft.fft(K, axis=0)
        def cmv(v):
            V = np.zeros((L2, n), complex); V[:l] = v.reshape(l, n)
            W = np.fft.ifft(np.einsum("fij,fj->fi", Kf, np.fft.fft(V, axis=0)), axis=0)
            return W[:l].reshape(-1)
        op = LinearOperator((l*n, l*n), matvec=lambda v: cmv(v) - cmv(cmv(v)), dtype=complex)
        k = 120
        while True:
            vals = eigsh(op, k=min(k, l*n-2), which="LA", return_eigenvectors=False, tol=1e-12)
            if vals.min() < thr or k >= l*n-2:
                break
            if 2*k > kmax:  # too many nontrivial modes for Lanczos: fall back to dense
                vals = None
                break
            k *= 2
        if vals is None:
            out.append(entropies(P, [l])[0]); continue
        q = vals[vals > thr]
        lam = 0.5 - np.sqrt(np.clip(0.25 - q, 0, None))  # eigenvalue of C below 1/2 with lam(1-lam)=q
        out.append(float(-np.sum(lam*np.log(lam) + (1-lam)*np.log(1-lam))))
    return out


def entropies(P, ls):
    N, n, _ = P.shape
    # C(r)_{ij} = <c^dag_{x+r,j} c_{x,i}>-type kernel; any consistent convention gives the same spectrum
    Cr = np.fft.fft(P, axis=0) / N  # Cr[r] = (1/N) sum_k e^{-2pi i k r/N} P(k)
    out = []
    for l in ls:
        idx = np.arange(l)
        R = (idx[:, None] - idx[None, :]) % N
        C = Cr[R].transpose(0, 2, 1, 3).reshape(l*n, l*n)
        C = 0.5*(C + C.conj().T)
        w = eigvalsh(C)
        w = w[(w > 1e-15) & (w < 1-1e-15)]
        out.append(float(-np.sum(w*np.log(w) + (1-w)*np.log(1-w))))
    return out


def slopes(ls, S, N):
    ls, S = np.array(ls, float), np.array(S)
    x = np.log(N/np.pi*np.sin(np.pi*ls/N))
    res = []
    for l0 in ls:
        sel = (ls >= l0) & (ls <= 2*l0)
        if sel.sum() >= 4 and 2*l0 <= ls.max():
            A = np.vstack([x[sel], np.ones(sel.sum())]).T
            coef, *_ = np.linalg.lstsq(A, S[sel], rcond=None)
            res.append((int(l0), 3*coef[0]))
    return res


def lgrid(lmax):
    ls = sorted(set(np.unique(np.round(np.geomspace(1, lmax, int(5*np.log2(lmax))+1)).astype(int)).tolist()))
    return ls


if __name__ == "__main__":
    name, N, dps, lmax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    t0 = time.time()
    if name.startswith("control:"):
        kfs = [float(x) for x in name.split(":")[1].split(",")]
        P = projectors_control(kfs, N); F = len(kfs)
        tag = "control_F%d" % F
    else:
        m = {"coef2": coefficient_n2, "chiral11": chiral, "dyadic11": dyadic_n11}.get(name)
        m = m() if m else wall(int(name[4:]))
        import os
        cache = f"data/P_{m['name']}_N{N}.npy"
        if os.path.exists(cache):
            P = np.load(cache)
        else:
            P = projectors_member(m, N, dps)
            if P.nbytes < 4e9:
                np.save(cache, P)
        tag = m["name"]
    t1 = time.time()
    ls = lgrid(min(lmax, N//2))
    S = entropies_lanczos(P, ls)
    out = dict(member=tag, N=N, dps=dps, l=ls, S=S, c_window=slopes(ls, S, N),
               t_projectors=t1-t0, t_entropy=time.time()-t1)
    json.dump(out, open(f"data/free_{tag}_N{N}.json", "w"))
    for l, c in out["c_window"][::6]:
        print(l, round(c, 4))
    print("time", t1-t0, time.time()-t1)
