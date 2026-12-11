import numpy as np, time
from ed import *; from heff import *; from common import in_P4
for L in (12, 16):
    mom = Momentum(L); J = jets_default(1)
    for eps in (0.05, 0.1):
        h, s = bond_eps(J, eps)
        for k in ((0, 3) if L == 12 else (0, 5)):
            f = lambda r: in_P4(r, L, 1)
            t0 = time.time(); (e1, A1, r1, p1), i1 = band_sector(mom, k, h, s, f, 'dense'); t1 = time.time()-t0
            t0 = time.time(); (e2, A2, r2, p2), i2 = band_sector(mom, k, h, s, f, 'fesh'); t2 = time.time()-t0
            H1, _ = des_cloizeaux(e1, A1); H2, _ = des_cloizeaux(e2, A2)
            print(L, eps, k, 'n4', len(e1), 'dE', abs(e1-e2).max(), 'dHdC', abs(H1-H2).max(), 'next', i1['next'], i2['next'],
                  'cg', i2['cg_its'], i2['cg_res'], 'times %.1f %.1f' % (t1, t2))
