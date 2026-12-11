"""Extended proxy sweep incl. umklapp flags. Writes proxy2.json."""
import json
import numpy as np
from proxy import analyse, proxy_set, KF
res = []
for F in (2, 3, 4, 6, 10):
    fs, _ = proxy_set(KF[F])
    for V1 in (-2.0, -1.0, -0.75, -0.5, -0.25, -0.1, -0.05, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0, 2.0):
        a = analyse(F, V1, lmax=2000.0)
        res.append(a)
        print(F, V1, "pos", a['luttinger_positive'], "l*", None if a['l_strong'] is None else round(a['l_strong'], 2),
              "xi", None if a['xi_cells'] is None else "%.3g" % a['xi_cells'], "rank", a['pinned_rank_heuristic'],
              [p[0] for p in a['strong_processes'][:3]], flush=True)
json.dump(res, open("proxy2.json", "w"), indent=1, default=float)
