"""Chiral n=11 member: dense interval entropies at larger l on the cached N=8192 ring (P from free.py)."""
import json
import numpy as np
from free import entropies
P = np.load("data/P_chiral_n11_V1_N8192.npy")
N = P.shape[0]
ls = [300, 420, 600]
out = {}
for l in ls:
    out[l] = entropies(P, [l])[0]
    print(l, out[l], flush=True)
json.dump(dict(N=N, S=out), open("data/free_chiral_n11_large_l.json", "w"))
