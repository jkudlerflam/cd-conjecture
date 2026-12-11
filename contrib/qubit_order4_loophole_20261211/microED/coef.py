"""Taylor coefficients of the exact (des Cloizeaux) effective Hamiltonian on a band space,
from dense momentum-sector ED at real eps on Chebyshev nodes and a polynomial fit.
heff_real returns the real-space matrix on the band configurations."""
import numpy as np
from ed import Momentum, bond_eps
from heff import des_cloizeaux

def heff_real(mom, J, eps, inband):
    L = mom.L
    h, s = bond_eps(J, eps)
    secs = []
    for k in range(L):
        Hk, reps, pers = mom.H_K(k, h, s)
        b = np.array([inband(int(r)) for r in reps], bool)
        if not b.any():
            continue
        e, v = np.linalg.eigh(Hk.toarray())
        n = b.sum()
        H, smin = des_cloizeaux(e[:n], v[b, :n])
        secs.append((k, H, reps[b], pers[b], e[n] - e[n-1]))
    allreps = sorted(set(int(r) for _, _, rr, _, _ in secs for r in rr))
    confs = sorted(set(int(mom.rep_of[0]) if False else c for r in allreps for c in
                       [int(((r << d) | (r >> (L-d))) & ((1 << L)-1)) if d else r for d in range(L)]))
    ci = {c: i for i, c in enumerate(confs)}
    Hr = np.zeros((len(confs),)*2, complex)
    for k, H, reps, pers, _ in secs:
        V = np.zeros((len(confs), len(reps)), complex)
        for i, (r, p) in enumerate(zip(reps, pers)):
            for j in range(p):
                c = int(((r << j) | (r >> (L-j))) & ((1 << L)-1)) if j else int(r)
                V[ci[c], i] = np.exp(-2j*np.pi*k*j/L)/np.sqrt(p)
        Hr += V @ H @ V.conj().T
    gap = min(g for *_, g in secs)
    return np.array(confs), Hr, gap

def taylor(mom, J, inband, emax=0.1, nodes=24, deg=13):
    x = np.cos(np.pi*(np.arange(nodes)+0.5)/nodes)
    data = []; gaps = []
    for xi in x:
        confs, H, g = heff_real(mom, J, emax*xi, inband)
        data.append(H); gaps.append(g)
    data = np.array(data)
    V = np.vander(x, deg+1, increasing=True)
    c, *_ = np.linalg.lstsq(V, data.reshape(nodes, -1), rcond=None)
    resid = np.abs(V @ c - data.reshape(nodes, -1)).max()
    coefs = c.reshape((deg+1,)+data.shape[1:])/emax**np.arange(deg+1)[:, None, None]
    return confs, coefs, resid, min(gaps)
