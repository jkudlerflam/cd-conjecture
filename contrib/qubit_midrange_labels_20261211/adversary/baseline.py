"""Baseline: residue-changing content of the DEFAULT chain's own eps^7, eps^8 effective terms (no extra jets)."""
import sys, json, numpy as np
from advhier import heff, classify, summarize, irreducible, irr_summary
q = int(sys.argv[1]); L = int(sys.argv[2]); m = 3 if q == 3 else 4
w, h, info = heff(L, q, {})
t = 128/3 if q == 3 else 1.0
res = {}
for j, k in enumerate((6, 7, 8)):
    s = summarize(classify(w, h[j], L, m))
    res[k] = s
    res[str(k)+'_irr8'] = irr_summary(irreducible(w, h[j], L, m, 8, Nmax=3)); print('IRR8', k, res[str(k)+'_irr8'])
    print('order', k)
    for c, v in s.items(): print('   ', c, 'n', v['n'], 'max', round(float(v['max']), 4), 'max/t', round(float(v['max'])/t, 4), 'ex', v['example'])
json.dump(res, open(f'baseline_q{q}_L{L}.json', 'w'), default=str, indent=1)
