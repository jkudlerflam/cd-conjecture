"""Priority 1: direct q=3 range-8 jet J sum(b+_x b_{x+1} b_{x+6} b+_{x+7} + h.c.) at eps^6; classify eps^6..8 change."""
import sys, json, time, numpy as np
import advhier
from advhier import heff, classify, summarize, irreducible, irr_summary
if len(sys.argv) > 4: advhier.NCAP = int(sys.argv[4])
q = int(sys.argv[1]); L = int(sys.argv[2]); J = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
m = 3 if q == 3 else 4
t0 = time.time()
if q == 3:
    spec = [((0, 1, 6, 7), (0, 1, 1, 0), (1, 0, 0, 1), J)]
else:
    spec = [((0, 1, 5, 8), (1, 0, 1, 0), (0, 1, 0, 1), J), ((0, 3, 7, 8), (0, 1, 0, 1), (1, 0, 1, 0), J)]
w, h0, i0 = heff(L, q, {})
w1, h1, i1 = heff(L, q, {6: spec})
assert (w == w1).all()
out = dict(q=q, L=L, J=J, info={k: str(v) for k, v in i1.items()})
for j, k in enumerate((6, 7, 8)):
    D = h1[j] - h0[j]
    out[k] = summarize(classify(w, D, L, m, Nmax=(3 if advhier.NCAP is None else min(3, advhier.NCAP - 4))))
    out[str(k)+'_irr8'] = irr_summary(irreducible(w, D, L, m, 8, Nmax=3))
    out[str(k)+'_irr7'] = irr_summary(irreducible(w, D, L, m, 7, Nmax=3))
    print('order', k, 'IRREDUCIBLE range-8:', out[str(k)+'_irr8'], flush=True)
    for c, v in out[k].items(): print('   ', c, v, flush=True)
out['time'] = time.time() - t0
json.dump(out, open(f'direct_q{q}_L{L}_J{J}.json', 'w'), default=str, indent=1)
print('time', out['time'], i1)
