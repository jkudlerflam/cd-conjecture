"""Step 1: full ED of the L=12 ring (all momentum sectors), default jets, q=1.
Identify the low band = lowest dim(P4) states; scaling and P4 weight."""
import numpy as np, time, json
from ed import *
from common import in_P4
L = 12; q = 1; J = jets_default(q); mom = Momentum(L)
out = {}
for eps in (0.05, 0.08):
    t0 = time.time(); h, s = bond_eps(J, eps)
    band, nxt, wmin = [], [], 1
    for k in range(L):
        Hk, reps, pers = mom.H_K(k, h, s)
        p4 = np.array([in_P4(r, L, q) for r in reps])
        e, v = np.linalg.eigh(Hk.toarray())
        n4 = p4.sum()
        band += list(e[:n4]); nxt.append(e[n4])
        w = (abs(v[p4, :n4])**2).sum(0); wmin = min(wmin, w.min())
    band = np.array(band)
    r = dict(eps=eps, dimP4=len(band), band_over_eps6=[band.min()/eps**6, band.max()/eps**6],
             next_over_eps4=min(nxt)/eps**4, min_P4_weight=wmin, one_minus_w_over_eps2=(1-wmin)/eps**2,
             secs=time.time()-t0)
    print(r); out[eps] = r
json.dump(out, open('step1_L12.json', 'w'), indent=1)
