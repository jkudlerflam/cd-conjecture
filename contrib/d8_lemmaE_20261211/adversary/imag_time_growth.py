"""Attack (b): growth of ||e^{sH} A e^{-sH}|| for 1D finite-range chains, and the
error of localizing H to a window of radius r.  Open chains, ED per S^z sector.
Models: XX (free), XXZ Delta=1 (integrable), XXZ Delta=0.5 + NNN J2=0.5 (non-integrable).
A = n_j - 1/2 at the centre (charge-conserving, like the even insertions of Lemma E).
Outputs imag_time_growth.json.  Claude Opus 5.5 adversary subagent, 2026-12-11.
"""
import numpy as np, itertools, json, sys
from scipy.linalg import eigh, expm

def basis(L, N):
    return [sum(1 << i for i in c) for c in itertools.combinations(range(L), N)]

def ham(L, N, Delta, J2, sites=None):
    """H = sum_{i} (c_i^dag c_{i+1} + h.c.) + Delta (n_i-1/2)(n_{i+1}-1/2) + J2 [NNN hop + zz] ; open.
    sites: restrict bonds to those fully inside the window 'sites' (set)."""
    B = basis(L, N); idx = {b: k for k, b in enumerate(B)}; D = len(B)
    H = np.zeros((D, D))
    def bonds(dist, amp_hop, amp_zz):
        for i in range(L - dist):
            j = i + dist
            if sites is not None and not (i in sites and j in sites):
                continue
            for k, b in enumerate(B):
                ni, nj = (b >> i) & 1, (b >> j) & 1
                H[k, k] += amp_zz * (ni - .5) * (nj - .5)
                if ni != nj and amp_hop != 0:
                    b2 = b ^ (1 << i) ^ (1 << j)
                    # JW sign for hopping between i<j: (-1)^{# occupied strictly between}
                    between = bin(b & (((1 << j) - 1) ^ ((1 << (i + 1)) - 1))).count('1')
                    H[idx[b2], k] += amp_hop * (-1) ** between
    bonds(1, 1.0, Delta)
    if J2:
        bonds(2, J2, J2)
    return H, B

def nop(B, j):
    return np.diag([((b >> j) & 1) - .5 for b in B])

def growth(L, Delta, J2, svals, sectors=None):
    j = L // 2
    res = np.zeros(len(svals))
    Ns = range(L + 1) if sectors is None else sectors
    for N in Ns:
        H, B = ham(L, N, Delta, J2)
        if len(B) < 2: continue
        E, V = eigh(H)
        A = V.T @ nop(B, j) @ V
        W = E[:, None] - E[None, :]
        for k, s in enumerate(svals):
            M = A * np.exp(s * W)
            res[k] = max(res[k], np.linalg.norm(M, 2))
    return res

def spectral_profile(L, Delta, J2, N):
    j = L // 2
    H, B = ham(L, N, Delta, J2)
    E, V = eigh(H); A = V.T @ nop(B, j) @ V
    W = np.abs(E[:, None] - E[None, :])
    bins = np.arange(0, W.max() + 1, 1.0)
    prof = []
    for a, b in zip(bins[:-1], bins[1:]):
        m = (W >= a) & (W < b)
        prof.append(float(np.abs(A[m]).max()) if m.any() else 0.0)
    return bins[:-1].tolist(), prof

def local_error(L, Delta, J2, N, s, r):
    j = L // 2
    H, B = ham(L, N, Delta, J2)
    Hr, _ = ham(L, N, Delta, J2, sites=set(range(max(0, j - r), min(L, j + r + 1))))
    A = nop(B, j)
    def ev(K):
        E, V = eigh(K)
        At = V.T @ A @ V
        return V @ (At * np.exp(s * (E[:, None] - E[None, :]))) @ V.T
    X, Xr = ev(H), ev(Hr)
    return float(np.linalg.norm(X - Xr, 2)), float(np.linalg.norm(X, 2))

if __name__ == "__main__":
    models = {"XX": (0.0, 0.0), "XXZ1": (1.0, 0.0), "XXZ_NNN": (0.5, 0.5)}
    svals = np.linspace(0, 4, 17)
    out = {"svals": svals.tolist(), "growth": {}, "profile": {}, "local_error": {}}
    for name, (D, J2) in models.items():
        for L in (10, 12, 14):
            secs = None if L <= 12 else [L // 2 - 1, L // 2, L // 2 + 1]
            g = growth(L, D, J2, svals, secs)
            out["growth"][f"{name}_L{L}"] = g.tolist()
            print(name, L, " ".join(f"{x:.3g}" for x in np.log(g)), flush=True)
        out["profile"][name] = spectral_profile(12, D, J2, 6)
        errs = {}
        for s in (0.5, 1.0, 2.0):
            errs[str(s)] = [local_error(12, D, J2, 6, s, r) for r in (1, 2, 3, 4, 5)]
        out["local_error"][name] = errs
        print(name, "local err", errs, flush=True)
    json.dump(out, open("imag_time_growth.json", "w"), indent=1)
