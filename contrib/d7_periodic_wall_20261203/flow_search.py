"""Largest spectral flow between k = 0 and k = pi reachable with a control family.

Net flow per half circle  F = n_-(H(0)) - n_-(H(pi)).  |F| zeros of det H are forced on
each half circle.  Subadditivity of the negative index gives |F| <= max(#neg, #pos) of
sym(T) for every background.  This script maximises the smooth margin
    m_F(x) = min( lambda_{j+1}(H(pi)),  -lambda_{j+F}(H(0)) )   over j (and the reverse sign),
which is positive iff flow F is realised, from many starts (Nelder-Mead).  [numerical]
Usage: python3 flow_search.py n F starts key1 key2 ...
"""
import json, os, sys
import numpy as np
from scipy.optimize import minimize
from bloch import profiles

HERE = os.path.dirname(os.path.abspath(__file__))
n, Fl, starts = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
keys = tuple(sys.argv[4:])
b = json.load(open(os.path.join(HERE, "certificates", "blocks_leading_n%d.json" % n)))
M = np.array(b["M_float"]); T = np.array(b["T_float"]); u = abs(T).max(); M /= u; T /= u
S = (T + T.T) / 2
P = profiles(n)


def margin(x):
    C = M + sum(xi * P[k] for xi, k in zip(x, keys))
    e0 = np.linalg.eigvalsh(C + 2 * S); ep = np.linalg.eigvalsh(C - 2 * S)
    best = -np.inf
    for a, b2 in ((e0, ep), (ep, e0)):
        for j in range(0, n - Fl + 1):
            lo = b2[j] if j < n else np.inf          # n_-(b2) <= j
            hi = -a[j + Fl - 1]                        # n_-(a) >= j + Fl
            best = max(best, min(lo, hi))
    return best


rng = np.random.default_rng(0)
res = []
for s in range(starts):
    x0 = rng.normal(size=len(keys)) * 10 ** rng.uniform(-4, 1)
    r = minimize(lambda x: -margin(x), x0, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-12, fatol=1e-14))
    res.append((-r.fun, r.x.tolist()))
res.sort(key=lambda t: -t[0])
out = dict(n=n, flow=Fl, keys=keys, best_margin=res[0][0], x=res[0][1], top5=[m for m, _ in res[:5]],
           symT_inertia=[int((np.linalg.eigvalsh(S) < 0).sum()), int((np.linalg.eigvalsh(S) > 0).sum())])
print(json.dumps(out))
json.dump(out, open(os.path.join(HERE, "data", "flow_n%d_F%d_%s.json" % (n, Fl, "_".join(keys))), "w"), indent=1)
