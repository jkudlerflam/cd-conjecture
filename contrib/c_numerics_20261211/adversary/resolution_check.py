"""Adversary: independent check of the pipeline's l*dk rule of thumb. Infinite chain, Fermi sea
|k|<1.0 plus a narrow pocket |k| in [1.5, 1.5+d] (true c = 3), exact Toeplitz block entropies,
c_eff(l) = 3 [S(2l) - S(l)] / ln 2."""
import json, numpy as np
def C(l, arcs):
    r = np.arange(l)[:, None] - np.arange(l)[None, :]
    out = np.zeros((l, l))
    for a, b in arcs:
        with np.errstate(invalid='ignore', divide='ignore'):
            v = (np.sin(b*r) - np.sin(a*r))/(np.pi*r)
        v[r == 0] = (b - a)/np.pi
        out += v
    return out
def S(l, arcs):
    e = np.linalg.eigvalsh(C(l, arcs)); e = e[(e > 1e-14) & (e < 1-1e-14)]
    return float(-(e*np.log(e)+(1-e)*np.log(1-e)).sum())
res = []
for d in (0.1, 0.03):
    for ld in (0.1, 0.3, 1.0, 2.0, 3.0, 5.0, 8.0, 15.0):
        l = int(round(ld/d))
        if l < 4 or 2*l > 1600: continue
        arcs = [(0, 1.0), (1.5, 1.5+d)]
        ce = 3*(S(2*l, arcs) - S(l, arcs))/np.log(2)
        res.append(dict(d=d, l=l, ld=l*d, c_eff=ce)); print(res[-1], flush=True)
json.dump(res, open('runs/resolution_check.json', 'w'), indent=1)
