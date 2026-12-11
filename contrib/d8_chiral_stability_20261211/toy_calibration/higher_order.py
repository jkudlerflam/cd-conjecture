"""[exact given k] Smallest mismatches of all charge-neutral multi-fermion processes sum_a l_a k_a = 0 mod 2pi
(l_a integers, sum l_a = 0, |l|_1 <= 2*order) for the toy, per phi. Quartic = order 2, sextic = 3, octic = 4 ...
Free scaling dimension 1/2 |l|^2 (equal-velocity, non-interacting). Also fragility's sextic list."""
import itertools, json, sys
import numpy as np
sys.path.insert(0, "/home/user/cd-conjecture/contrib/d8_fragility_20261211/rg")
from fragility import FermiSet, wrap
from band import fermi

out = []
for phi in (0.0, 0.03, 0.05, 0.1, 0.2):
    ks, v, _ = fermi(phi, 0.25)
    best = {}
    for l in itertools.product(range(-4, 5), repeat=4):
        l = np.array(l)
        if l.sum() != 0 or not l.any():
            continue
        o = np.abs(l).sum() // 2   # number of psi^dag (= number of psi)
        if o < 2 or o > 8:
            continue
        mis = abs(float(wrap(l @ ks)))
        # skip pure forward (l with only pairs within same point cancel) -> l nonzero means non-forward
        key = int(o)
        best.setdefault(key, []).append((mis, l.tolist(), 0.5 * float(l @ l)))
    rec = dict(phi=phi, k=ks.tolist())
    for o in sorted(best):
        b = sorted(best[o])[:3]
        rec[f"order{2*o}"] = b
        print(phi, f"{2*o}-fermion", [(round(m, 4), l, d) for m, l, d in b])
    rec["fragility_sextic"] = FermiSet(ks, v).sextic_processes(tol=0.5)[:5]
    out.append(rec)
json.dump(out, open("data/higher_order.json", "w"), indent=1)
