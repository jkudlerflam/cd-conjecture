"""Refine projector-smoothness peaks at the largest unresolved jumps of a cached P(k) grid
(jumps with no filling change). Prints max ||dP/dk||/sqrt2 found in each jump interval."""
import sys, json
import numpy as np
import mpmath as mp
from members import wall, chiral
from bands import mp_member
from xi import lam
name, dps, top = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
m = {"wall_n10_N16384": lambda: wall(10), "wall_n6_N32768": lambda: wall(6), "wall_n3_N65536": lambda: wall(3),
     "chiral_n11_V1_N8192": chiral}[name]()
P = np.load(f"data/P_{name}.npy"); N = P.shape[0]
d = np.linalg.norm(np.roll(P, -1, axis=0) - P, axis=(1, 2))
tr = np.real(np.einsum("kii->k", P)); fs = np.abs(np.roll(tr, -1) - tr) > 0.5
cand = [i for i in np.argsort(d)[::-1] if not fs[i]][:top]
mp.mp.dps = dps
T, M = mp_member(m)
res = []
for i in cand:
    a, b = 2*np.pi*i/N, 2*np.pi*(i+1)/N
    ks = np.linspace(a, b, 41)
    vals = [lam(T, M, k)[0] for k in ks]
    j = int(np.argmax(vals))
    lo, hi = ks[max(j-1, 0)], ks[min(j+1, 40)]
    for _ in range(3):
        ks = np.linspace(lo, hi, 21); vals = [lam(T, M, k)[0] for k in ks]; j = int(np.argmax(vals))
        lo, hi = ks[max(j-1, 0)], ks[min(j+1, 20)]
    res.append((float(ks[j]), float(d[i]), max(vals)/np.sqrt(2)))
    print(res[-1], flush=True)
json.dump(dict(member=name, peaks=res), open(f"data/xi_refine_{name}.json", "w"))
