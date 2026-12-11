"""cross-check gm.py against the adversary's med.py (m=3,4) at the published points."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../adversary/round2'))
import numpy as np, gm, med
for m in (3, 4, 5, 6): print('m', m, 'contacts', gm.contact_gaps(m, 20), 'moves', gm.swap_moves(m))
for q, m, L, c, J in [(1, 4, 32, (1, 1, 1, 1), 0.1), (1, 4, 32, (0, 1, 1, 2), 0.1), (1, 4, 32, (0, 0, 2, 2), 0.1), (3, 3, 36, (1, 2, 3), 0.25), (3, 3, 36, (0, 3, 3), 0.25), (3, 3, 36, (2, 2, 2), 0.25)]:
    P = L // m; t = med.PAR[q]['t']
    kw = dict(J=J, J2=J) if q == 1 else dict(J=J, Js=J)
    e_med = min(med.low(med.build(q, L, c, k, **kw), 1)[0] for k in range(P)) / t
    e_gm = min(gm.low(gm.build(m, L, c, k, J)) for k in range(P))
    print(q, L, c, J, 'med', round(e_med, 6), 'gm', round(e_gm, 6), 'diff', e_gm - e_med)
