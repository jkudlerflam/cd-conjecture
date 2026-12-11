"""Own ED of the one-orbital band proxy: eps(k) ∝ prod_a (cos k - cos k_a), max|eps|=1, + V n_x n_{x+1}; periodic ring
(true fermion PBC). Charge gap and nn density correlations."""
import sys; sys.dont_write_bytecode=True
import numpy as np, itertools, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from math import comb
def hoppings(kfs):
    p = np.poly1d([1.0])
    for ka in kfs: p = p*np.poly1d([1.0, -np.cos(ka)])
    ks = np.linspace(0, 2*np.pi, 4096, endpoint=False)
    e = p(np.cos(ks)); e /= np.abs(e).max()
    t = np.fft.ifft(e).real
    return t[:len(kfs)+1]
def basis(L, Nf):
    states = np.array([sum(1 << i for i in c) for c in itertools.combinations(range(L), Nf)], dtype=np.int64)
    return np.sort(states)
def popcount(x):
    x = x.copy(); c = np.zeros_like(x)
    while x.any(): c += x & 1; x >>= 1
    return c
def H(L, Nf, t, V):
    s = basis(L, Nf); D = len(s); idx = {}
    rows, cols, vals = [], [], []
    occ = ((s[:, None] >> np.arange(L)) & 1)
    diag = t[0]*Nf + V*np.sum(occ*np.roll(occ, -1, axis=1), axis=1)
    rows.append(np.arange(D)); cols.append(np.arange(D)); vals.append(diag)
    for r in range(1, len(t)):
        if abs(t[r]) < 1e-14: continue
        for x in range(L):
            y = (x+r) % L
            for a, b in ((x, y), (y, x)):  # c^dag_a c_b
                m = (occ[:, b] == 1) & (occ[:, a] == 0)
                src = s[m]; new = src ^ (1 << a) ^ (1 << b)
                lo, hi = min(a, b), max(a, b)
                mask = sum(1 << i for i in range(lo+1, hi))
                sign = (-1.0)**popcount(src & mask)
                rows.append(np.searchsorted(s, new)); cols.append(np.nonzero(m)[0]); vals.append(t[r]*sign)
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))
def E0(L, Nf, t, V, k=1):
    h = H(L, Nf, t, V)
    return np.sort(eigsh(h, k=k, which="SA", tol=1e-11)[0])
if __name__ == "__main__":
    kfs = [0.388825241685, 1.570796327806, 2.752767414022]
    t = hoppings(kfs); print("t_r", t)
    for V in (0.0, 1.0):
        for L in (12, 16, 20, 24):
            if L == 24 and V == 0: continue
            n = L//2
            e = E0(L, n, t, V, 2); ep = E0(L, n+1, t, V)[0]; em = E0(L, n-1, t, V)[0]
            dc = ep+em-2*e[0]
            print("V=%g L=%d E0/L=%.6f gap1=%.4f  L*gap1=%.3f  charge gap=%.4f L*dc=%.3f" % (V, L, e[0]/L, e[1]-e[0], L*(e[1]-e[0]), dc, L*dc), flush=True)
