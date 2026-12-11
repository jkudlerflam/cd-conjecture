"""Round-3 adversary: is the largesize c=4 calibration failure (chi<=200 -> c_fit 0.2-1.6) intrinsic or a convergence
problem?  Exact free-fermion Schmidt spectrum of k=4 interleaved open XX chains (L=128, N=16) at the middle cut;
optimal chi-truncation entropy and discarded weight; and the DMRG energy error recorded in the run file."""
import json, os, itertools, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, '../../largesize/runs/calib_k4_L128_N16.json')))
k, L, N = 4, 128, 16; Lc = L // k; n = N // k
h = -(np.eye(Lc, k=1) + np.eye(Lc, k=-1)); w, v = np.linalg.eigh(h); C = v[:, :n] @ v[:, :n].T
Eex = 2 * w[:n].sum() * k / 2 / 2   # same normalisation as calib.py (Ex/2)
def spec(lc):
    nu = np.clip(np.linalg.eigvalsh(C[:lc, :lc]), 0, 1)
    p = np.array([1.0])
    for x in nu:
        p = np.concatenate([p * x, p * (1 - x)])
    return np.sort(p[p > 1e-18])[::-1]
cut = L // 2   # sites 0..63 | 64..
ps = [spec(len(range(f, cut, k))) for f in range(k)]
P = ps[0]
for q in ps[1:]:
    P = np.sort(np.outer(P, q).ravel())[::-1][:200000]
S = lambda p: float(-(p * np.log(p)).sum())
print('exact S_mid', S(P / P.sum()), 'file', d['exact'][cut - 1])
for chi in (64, 128, 200, 400, 1000):
    p = P[:chi]; print('chi', chi, 'optimal-trunc S', round(S(p / p.sum()), 3), 'discarded weight', 1 - p.sum())
for r in d['res']:
    print('DMRG chi', r['chi'], 'E', r['E'], 'Eexact', Eex, 'dE', r['E'] - Eex, 'Smid', r['S'][cut - 1])
