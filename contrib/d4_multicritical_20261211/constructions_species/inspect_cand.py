"""Inspect a candidate from search_s*.json: species table at several L, n up to NMAX.
Usage: python3 inspect_cand.py search_s1.json IDX "12,14" NMAX"""
import sys, json, numpy as np
from species import inchworm, species
R = json.load(open(sys.argv[1]))['results']
R.sort(key=lambda r: -r['J'])
r = R[int(sys.argv[2])]
p = np.array(r['p'])
print('J', r['J'], 'p', np.round(p, 4).tolist())
for L in map(int, sys.argv[3].split(',')):
    o, E, C = species(inchworm(p), L, int(sys.argv[4]))
    es = np.array([x['e'] for x in o]); es0 = es.min()
    print(f'L={L}')
    for x in o:
        print(f"  n={x['n']} K={x['K']}/{L} e-e*={x['e']-es0:+.4f} bound={x['bound']} gap={x['gap']:.4f} curv={x['curv']:.3f}  E(K)-E_min:", ' '.join(f'{v:.2f}' for v in E[x['n']] - E[x['n']].min()))
