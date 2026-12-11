import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../adversary/round2'))
import numpy as np, gm, med
for q, m, L, c, J in [(1, 4, 32, (1, 1, 1, 1), 0.1), (1, 4, 48, (1, 2, 1, 2), 0.1), (3, 3, 36, (1, 2, 3), 0.25), (3, 3, 36, (2, 2, 2), 0.25)]:
    t0 = time.time(); P = L // m; t = med.PAR[q]['t']
    kw = dict(J=J, J2=J) if q == 1 else dict(J=J, Js=J)
    e_med = min(med.low(med.build(q, L, c, k, **kw), 1)[0] for k in range(P)) / t
    H = gm.build_rs(m, L, c, J); e = gm.low_rs(H)[0]
    print(q, L, c, J, 'dim', H.shape[0], 'med', round(e_med, 8), 'gm_rs', round(e, 8), 'diff', e - e_med, round(time.time() - t0, 1), flush=True)
