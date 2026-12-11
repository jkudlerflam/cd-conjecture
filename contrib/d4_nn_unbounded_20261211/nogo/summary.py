"""Summarise sectors4_*.json (section A3 of README).  Usage: python3 summary.py"""
import json, os
from collections import Counter

def load(L, o):
    f = f'sectors4_L{L}_o{o}.json'
    return {r['mask']: r for r in json.load(open(f))} if os.path.exists(f) else None

D = {(L, o): load(L, o) for L in (6, 8, 10) for o in (1, 2)}
F = {r['mask']: r for r in json.load(open('faces4.json'))}
print('available:', [k for k, v in D.items() if v])
for (L, o), d in D.items():
    if not d:
        continue
    c = Counter(r['res']['generic'][0] == 1 for r in d.values())
    # faces where generic sectors > number of SCCs (distinct phases are separate sectors on small rings)
    extra = [m for m, r in d.items() if r['n'] and r['res']['generic'][0] > len(F[m]['sccs'])]
    print(f'L={L} order={o}: classes={len(d)}, generic single-sector={c[True]}, multi={c[False]}, '
          f'generic sectors > #SCCs: {len(extra)}')
# label-protecting laws: faces/laws with many sectors at order 1, and what order 2 does (L=6 and L=8)
for L in (6, 8):
    a, b = D[(L, 1)], D[(L, 2)]
    if not (a and b):
        continue
    tot = lift = keep = 0
    for m in b:
        for law, v in a[m]['res'].items():
            if law == 'generic' or v[0] < 10:
                continue
            tot += 1
            w = b[m]['res'][law][0]
            if w <= v[0] / 2:
                lift += 1
            if w == v[0]:
                keep += 1
    print(f'L={L}: (face,law) pairs with >=10 first-order sectors: {tot}; halved or better at order 2: {lift}; '
          f'unchanged at order 2: {keep}')
for name, m in (('increasing-word face H_inc', 6623), ('3-species blockade', 4383)):
    print(name, {k: (d[m]['n'] if d and m in d else None) for k, d in D.items()})
    for law in ('generic', 'q=-3,-2,-1,1', 'q=-3,-2,-1,0', 'q=-3,-2,-2,-1', 'q=-3,-3,-2,-1'):
        print('  ', law, {f'L{k[0]}o{k[1]}': tuple(d[m]['res'][law]) for k, d in D.items() if d and m in d})
