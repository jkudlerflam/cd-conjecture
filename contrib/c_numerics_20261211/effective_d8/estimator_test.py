"""Calibrate open-chain c estimators on exact free band proxies (same Fermi momenta, same N as DMRG)."""
import numpy as np
from dmrg import band_terms, free_open, ent_cuts
K = {2: [0.809417375509, 2.33217528746], 3: [0.388825241685, 1.570796327806, 2.752767414022],
     4: [0.587479955077, 1.257302378964, 1.88429027465, 2.554112698538]}

def est(S, N, w, lo=0.2, hi=0.8):
    S = np.array(S); x = np.arange(1, N)
    if w:
        Ss = np.array([S[max(0, i-w):i+w+1].mean() for i in range(len(S))])
        # chord also averaged
        ch = np.log(2*N/np.pi*np.sin(np.pi*x/N))
        chs = np.array([ch[max(0, i-w):i+w+1].mean() for i in range(len(S))])
    else:
        Ss, chs = S, np.log(2*N/np.pi*np.sin(np.pi*x/N))
    sel = (x >= lo*N) & (x <= hi*N)
    A = np.vstack([chs[sel], np.ones(sel.sum())]).T
    return 6*np.linalg.lstsq(A, Ss[sel], rcond=None)[0][0]

def doubling(S1, N1, S2, N2):
    return 6*(S2[N2//2-1] - S1[N1//2-1])/np.log(N2/N1)

if __name__ == "__main__":
    for F, kf in K.items():
        res = []
        for N in (24, 48, 96, 192, 400):
            n, one, two = band_terms(N, kf, 0.0)
            Nf, C, E = free_open(N, one)
            S = ent_cuts(C, 1)
            res.append((N, round(est(S, N, 0), 3), round(est(S, N, 2), 3), round(est(S, N, 4), 3)))
        print(F, res)
