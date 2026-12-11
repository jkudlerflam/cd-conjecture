"""ED check: order-4 two-particle penalties c3,c4 (q=1, L=12) under random real jets at orders 1-4
(v1; a2,b2,v2; all of order 3; all of order 4), with order-3 one-body counterterms (u3,t3,f3,scalar)
fitted so that the order-3 coefficient on P2 vanishes.  Does c3 depend on anything but q'=p2?"""
import numpy as np, json, time, sys
from ed import *; from coef import taylor; from common import *
L = 12; mom = Momentum(L); rng = np.random.default_rng(7); out = []
inP2 = lambda s: blockade(s, L) and in_P4(s, L, 1, tuned=True)
CT = [('u', 1.), ('t', 1.), ('t', 1j), ('f', 1.), ('f', 1j), ('s', 1.)]
def ctops(confs):
    ops = []
    for key, val in CT:
        if key == 's':
            ops.append(L*np.eye(len(confs)))
        else:
            M = full_H(L, {1: {key: val}}, 1.0)
            ops.append(M[confs][:, confs].toarray())
    return ops
amp = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3
for trial in range(5):
    ex = {1: {'v': amp*rng.normal()}, 2: {'a': amp*rng.normal(), 'b': amp*rng.normal(), 'v': amp*rng.normal()},
          3: {k: amp*rng.normal() for k in KEYS}, 4: {k: amp*rng.normal() for k in KEYS}}
    if trial == 0:
        ex = {3: {'p': 0.5}}
    J = add(jets_default(1), ex); t0 = time.time()
    confs, C, resid, gap = taylor(mom, J, inP2, emax=0.08)
    ops = ctops(confs)
    Am = np.array([o.ravel() for o in ops]).T; bm = C[3].ravel()
    c, *_ = np.linalg.lstsq(np.vstack([Am.real, Am.imag]), np.concatenate([bm.real, bm.imag]), rcond=None)
    res3 = abs(Am @ c - bm).max()
    ct = {}
    for (key, val), x in zip(CT, c):
        ct[key] = ct.get(key, 0) - x*val
    J = add(J, {3: ct})
    confs, C, resid, gap = taylor(mom, J, inP2, emax=0.08)
    idx = {int(cc): i for i, cc in enumerate(confs)}
    d = lambda g: C[4][idx[1 | (1 << g)], idx[1 | (1 << g)]].real
    r = dict(trial=trial, extra={str(k): v for k, v in ex.items()}, ct3={k: complex(v) for k, v in ct.items()},
             h3_nononebody_resid=float(res3), max_h3_after=float(abs(C[3]).max()),
             c3=d(3)-d(6), c4=d(4)-d(6), c5=d(5)-d(6), fit_resid=float(resid), secs=time.time()-t0)
    print(r, flush=True); out.append(r)
json.dump(out, open('penalty_jets_L12.json', 'w'), indent=1, default=str)
