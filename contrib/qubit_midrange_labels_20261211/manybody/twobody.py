"""Two unlike labels on a long ring (the dilute grand-canonical instability).
At mu6=-2t every single-residue state has E=0, so a mixed pair with E<0 destroys the
like-label ground state.  For each total T^m momentum K: J_b(K) = smallest J>0 with E0<0.
Exact threshold at K=0 (zero-energy constant solutions on both half-lines):
  q=1: (2J)^2 = 2t (2t + 10/3)        -> J_b = sqrt(8/3) t
  q=3: (2J+Js)^2 = 8t^2 - 4t^2/(1+4/t) -> |2J+Js| = sqrt(152/35) t
"""
import json, sys
import numpy as np
from model import *

def solve(q, L, ratio, sgn, kidx):
    m = params(q)['m']; t = params(q)['t']; c = (1, 1) + (0,) * (m - 2)
    H0, X = parts(q, L, c, kidx, ratio=ratio)
    H0 = H0.toarray(); X = X.toarray()
    f = lambda J: np.linalg.eigvalsh(H0 + sgn * J * t * X)[0]
    lo, hi = 0.0, 0.25
    while f(hi) > 0:
        lo, hi = hi, hi * 2
        if hi > 64: return None
    for _ in range(45):
        mid = (lo + hi) / 2
        if f(mid) > 0: lo = mid
        else: hi = mid
    return (lo + hi) / 2

if __name__ == '__main__':
    out = {'exact_q1': np.sqrt(8/3), 'exact_q3_link': np.sqrt(152/35)}
    for q, ratios, L in [(1, [None], 192), (3, [1.0, 0.0, -1.0, 0.5, -0.5, -2.0, 2.0], 192)]:
        P = L // params(q)['m']
        for ratio in ratios:
            for sgn in (1, -1):
                jk = [solve(q, L, ratio, sgn, k) for k in range(P // 2 + 1)]
                jk_ = [x if x is not None else np.inf for x in jk]
                kmin = int(np.argmin(jk_))
                key = f'q{q}_L{L}_ratio{ratio}_sign{sgn}'
                out[key] = dict(Jb_min=jk_[kmin], kidx_min=kmin, P=P,
                                Jb_K=[None if x is None else round(x, 6) for x in jk])
                print(key, jk_[kmin], kmin, [round(x, 3) if x else None for x in jk[::4]], flush=True)
    json.dump(out, open('twobody.json', 'w'), indent=1)
