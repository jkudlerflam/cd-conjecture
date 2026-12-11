"""Check amodel against manybody/model.py (Sector) for random couplings."""
import numpy as np, sys
from amodel import *
from model import Sector, params
err = 0
for q, L, c, k in [(1, 24, (1, 1, 0, 1), 1), (1, 32, (1, 1, 1, 1), 0), (3, 24, (1, 2, 1), 2), (3, 30, (2, 2, 1), 0)]:
    t = params(q)['t']; reps = enum_reps(L, 4 if q == 1 else 3, sum(c), c)
    pr = build(q, L, c, k, reps)
    J, Js = 1.3, -0.7
    dV = {5: 0.4, 7: -0.9}
    S = Sector(q, L, c, k, J=J * t, Js=Js * t, dV={g: v * t for g, v in dV.items()}, reps=reps)
    A = S.matrix().toarray(); B = assemble(pr, J=J, Js=Js if q == 3 else None, dV=dV, t=t).toarray()
    e = abs(np.linalg.eigvalsh(A) - np.linalg.eigvalsh(B)).max(); err = max(err, e)
    print(q, L, c, k, pr['n'], e)
print('max err', err)
