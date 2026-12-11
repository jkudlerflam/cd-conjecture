"""Linear span>R contamination of a family of order-3 'cluster -> particle' jets (q=1), to find a combination that
cancels the irreducible span-8 contamination of Wb while keeping the Wa-Wb exchange.
Candidate Wb_K: annihilate the 4 sites of cluster K and create the site x+8 (window K u {x+8}, range <= 7)."""
import sys, json, itertools
import numpy as np
from rmicro import term
from composite import run
L = int(sys.argv[1]); R = 7; lam = 1e-2; EXACT = len(sys.argv) > 2 and sys.argv[2] == 'exact'
cands = {}
for K in itertools.combinations(range(2, 8), 4):           # sites relative to x, within x+2..x+7
    occ = sorted(K)
    if not any(occ[i + 1] - occ[i] == 1 for i in range(3)):
        continue
    lo = occ[0]
    fac = {s - lo: 'A' for s in occ}; fac[8 - lo] = 'C'
    width = 8 - lo + 1
    if EXACT:
        for j in range(width):
            fac.setdefault(j, 'E')
    if width > R:
        continue
    cands[str(K)] = term(width, 1., fac)
res = {}
for name, w in cands.items():
    rep, _ = run(1, L, {3: [lam * w]}, R, verbose=False)
    v = {str((e['inp'], e['out'])): [e['amp'][0] / lam, e['amp'][1] / lam] for e in rep['span_gt_R']
         if np.hypot(*e['amp']) / lam > 1e-6}
    res[name] = dict(span_gt_R=v, ct=[rep.get('ct4_P2_residual'), rep.get('ct5_residual')],
                     o45=[rep['order4_change'], rep['order5_change']])
    print(name, v, flush=True)
json.dump(res, open(f'wbfamily_L{L}' + ('_exact' if EXACT else '') + '.json', 'w'), indent=1)
