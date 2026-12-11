"""Adversary round 3: rerun families/lbfam.search_all with a looser member range for w (W_MAX), to see whether the
d7 r=8 l=3 'no survivor' result depends on the families' assumption 0 < w <= 1/2.
usage: python3 r3_lb_wmax.py d7|d8 r l WMAX"""
import sys, os, json, time
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'families'))
import lbfam, bonds
which, r, l, wm = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), Fraction(sys.argv[4])
lbfam.W_MAX = wm
if which == 'd8':
    pats, d, L = bonds.d8_patterns(), 8, bonds.L8
    order = [L.index(x) for x in ('0', '1', 'A', 'XA', 'B', 'XB', 'P', 'Q')]
else:
    pats, d, L = bonds.d7_patterns(), 7, bonds.L7
    order = [L.index(x) for x in ('0', '1', 'A', 'XA', 'B', 'XB', 'W')]
t0 = time.time(); stats = {}; surv = []
for W, kinds, res in lbfam.search_all(d, l, r, pats, order, stats=stats):
    surv.append({L[c]: ''.join(map(str, W[c])) for c in range(d)})
print(json.dumps(dict(bond=which, r=r, l=l, W_MAX=str(wm), n_survive=len(surv), survivors=surv[:20],
                      stats={str(k): v for k, v in stats.items()}, t=round(time.time() - t0, 1))), flush=True)
