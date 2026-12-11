"""Adversary: independent free-fermion ring entropies for random generic Fermi seas (own code:
occupied set chosen directly in k-space on the ring, Peschel formula), fitted (a) with the
pipeline's cfit.c_ring and (b) with an independent plain least-squares fit of
S = (c/3) ln[(L/pi) sin(pi x/L)] + a over x in [L/8, L/2] (no oscillation model)."""
import sys, json
import numpy as np
sys.path.insert(0, '../pipeline')
import cfit as cf

def ring_S(L, occ_k):
    x = np.arange(L)
    # C_{ij} = (1/L) sum_occ e^{ik(i-j)} -> Toeplitz in i-j
    col = np.exp(1j*np.outer(x, occ_k)).sum(1)/L
    S = []
    for l in range(1, L):
        idx = np.arange(l)
        C = col[np.abs(idx[:, None]-idx[None, :])]
        C = np.where(idx[:, None] >= idx[None, :], C, C.conj())
        e = np.linalg.eigvalsh(C); e = e[(e > 1e-13) & (e < 1-1e-13)]
        S.append(float(-(e*np.log(e)+(1-e)*np.log(1-e)).sum()))
    return np.arange(1, L), np.array(S)

def sea(L, F, rng):
    # F disjoint occupied arcs symmetric under k->-k (F Fermi pairs), random generic endpoints
    while True:
        pts = np.sort(rng.uniform(0.05, np.pi-0.05, F))
        if np.min(np.diff(np.r_[0, pts, np.pi])) > 0.15: break
    ks = 2*np.pi*np.arange(L)/L; ks = np.where(ks > np.pi, ks-2*np.pi, ks)
    a = np.abs(ks)
    # occupied: |k| in [0,p1] U [p2,p3] U ... (alternating)
    occ = np.zeros(L, bool)
    edges = np.r_[0.0, pts] if F % 2 == 1 else np.r_[pts]
    for j in range(0, len(edges)-1, 2):
        occ |= (a >= edges[j]) & (a < edges[j+1])
    if F % 2 == 0:
        pass
    return ks[occ], pts

if __name__ == '__main__':
    out = []
    for F in (2, 3, 6):
        for L in (257, 513):
            for seed in range(3):
                rng = np.random.default_rng(100*F+seed)
                occk, pts = sea(L, F, rng)
                # count Fermi pairs actually realised
                x, S = ring_S(L, occk)
                est = cf.c_ring(S, L, x)
                m = (x >= L//8) & (x <= L//2)
                X = np.log(L/np.pi*np.sin(np.pi*x[m]/L))
                c_plain = 3*np.polyfit(X, S[m], 1)[0]
                r = dict(F=F, L=L, seed=seed, kF=pts.tolist(), c_ring=est.value, c_ring_sys=est.sys, c_plain=c_plain)
                out.append(r); print(r, flush=True)
    json.dump(out, open('runs/ring_check.json', 'w'), indent=1)
