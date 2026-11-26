"""Entropy deficit of one gapped Dirac mode on an open chain, with the repo's estimator.
XX chain H = -sum (c+_j c_j+1 + h.c.) + m sum (-1)^j n_j at half filling: v = 2, soliton (fermion) mass m,
M = m/v in inverse sites.  c_two(L -> 2L) = (6/ln2)(Sbar_W(2L) - Sbar_W(L)), Sbar_W = mean S(l), |l - L/2| <= W."""
import numpy as np, sys
def S_cuts(L, m, W):
    H = np.zeros((L, L))
    for j in range(L - 1): H[j, j+1] = H[j+1, j] = -1.0
    H[np.arange(L), np.arange(L)] = m * (-1.0) ** np.arange(L)
    e, U = np.linalg.eigh(H)
    Uo = U[:, :L // 2]
    C = Uo @ Uo.T
    out = []
    for l in range(L // 2 - W, L // 2 + W + 1):
        nu = np.linalg.eigvalsh(C[:l, :l]); nu = np.clip(nu, 1e-15, 1 - 1e-15)
        out.append(float(-np.sum(nu * np.log(nu) + (1 - nu) * np.log(1 - nu))))
    return np.mean(out)
if __name__ == "__main__":
    k = 6 / np.log(2)
    if __name__ == "__main__":
      for W in (6,):
        base = {L: S_cuts(L, 0.0, W) for L in (128, 256, 512)}
        c0 = k * (base[512] - base[256]); c0b = k * (base[256] - base[128])
        print(f"W={W} massless: c_two(128->256)={c0b:.4f} c_two(256->512)={c0:.4f}")
        for xi in (64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384):
            m = 2.0 / xi
            s = {L: S_cuts(L, m, W) for L in (256, 512)}
            c = k * (s[512] - s[256])
            print(f"  xi=1/M={xi:6d}  M*512={512/xi:6.3f}  c_two(256->512)={c:.4f}  ratio={c/c0:.4f}  deficit={c0-c:.4f}")
