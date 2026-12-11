"""Independent ED check of the order-4 two-particle penalties c3, c4 on P2 (q=1 jets with
modified order-2 pair creation p2 = q'), to compare with construction's formula
c3 = (2/3)|q'-3|^2, c4 = |q'-1|^2."""
import numpy as np, json, time, sys
from ed import *; from coef import taylor; from common import *
L = int(sys.argv[1]) if len(sys.argv) > 1 else 12
mom = Momentum(L); out = []
inP2 = lambda s: blockade(s, L) and in_P4(s, L, 1, tuned=True)
for qp in (1., 3., 2., 1+1j, 3-0.5j):
    t0 = time.time()
    J = jets_default(1); J[2]['p'] = qp
    confs, C, resid, gap = taylor(mom, J, inP2)
    idx = {int(c): i for i, c in enumerate(confs)}
    d = lambda g, k: C[k][idx[1 | (1 << g)], idx[1 | (1 << g)]].real
    gref = L//2
    r = dict(qp=str(qp), c3=d(3, 4)-d(gref, 4), c4=d(4, 4)-d(gref, 4), c5=d(5, 4)-d(gref, 4),
             pred_c3=2/3*abs(qp-3)**2, pred_c4=abs(qp-1)**2,
             max_h2=float(abs(C[2]).max()), max_h3=float(abs(C[3]).max()),
             offdiag_h4_2body=float(max(abs(C[4][idx[1 | (1 << g)], idx[1 | (1 << g2)]]) for g in range(3, L-2) for g2 in range(3, L-2) if g != g2)),
             fit_resid=float(resid), min_gap=float(gap), secs=time.time()-t0)
    print(r, flush=True); out.append(r)
json.dump(out, open('penalty_check_L%d.json' % L, 'w'), indent=1)
