"""Interval entropies at a few l from a cached projector array; local slopes c between consecutive l."""
import json, sys, time
import numpy as np
from free import entropies_lanczos
name, ls = sys.argv[1], [int(a) for a in sys.argv[2].split(",")]
P = np.load(f"data/P_{name}.npy")
N = P.shape[0]
S = {}
for l in ls:
    t = time.time()
    S[l] = entropies_lanczos(P, [l])[0]
    print(l, S[l], round(time.time()-t, 1), flush=True)
ch = lambda l: np.log(N/np.pi*np.sin(np.pi*l/N))
c = [(a, b, 3*(S[b]-S[a])/(ch(b)-ch(a))) for a, b in zip(ls, ls[1:])]
print(c)
json.dump(dict(member=name, N=N, S=S, c_local=c), open(f"data/targeted_{name}.json", "w"))
