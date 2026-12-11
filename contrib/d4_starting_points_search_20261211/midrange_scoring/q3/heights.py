"""Label-walk diagnostics of k=0 ground states (red.py, L<=60).  Label word read around the ring: step d = label
difference of consecutive particles (gap 3/6/.. -> d=0, gap 7 -> d=1 (+1), gap 5 -> d=2 (-1)); height h = walk with
steps 0,+1,-1.  Reports <fraction of d=0,1,2 steps>, <height range (max-min)>, P(range<=k), <W^2> (W = winding =
(#(+1)-#(-1))/3), and P(gap = 6+) (non-contact gaps).  usage: python heights.py J L:c L:c ..."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from red import Sector
J = float(sys.argv[1]); res = []
for a in sys.argv[2:]:
    L, c = a.split(':'); L = int(L); c = tuple(int(x) for x in c.split(','))
    S = Sector(L, c); w, v = S.levels(J, k=1); p = v**2; p /= p.sum(); N = S.N
    fd = np.zeros(3); rng = np.zeros(S.n); W2 = 0; nc = 0
    for i, s in enumerate(S.reps):
        xs = [x for x in range(L) if (int(s) >> (L - 1 - x)) & 1]
        gs = [(xs[(j + 1) % N] - xs[j]) % L or L for j in range(N)]
        ds = [g % 3 for g in gs]
        h = np.cumsum([0] + [{0: 0, 1: 1, 2: -1}[d] for d in ds[:-1]])
        rng[i] = h.max() - h.min()
        W = sum({0: 0, 1: 1, 2: -1}[d] for d in ds) / 3
        W2 += p[i] * W * W
        for d in ds: fd[d] += p[i] / N
        nc += p[i] * sum(1 for g in gs if g not in (3, 5, 7)) / N
    r = dict(J=J, L=L, c=c, E=float(w[0]), f_d=fd.round(4).tolist(), range_mean=float(p @ rng),
             P_range_le2=float(p[rng <= 2].sum()), P_range_le3=float(p[rng <= 3].sum()), W2=float(W2), noncontact=float(nc))
    print(r, flush=True); res.append(r)
json.dump(res, open(f'data/heights_J{J}.json', 'w'), indent=0)
