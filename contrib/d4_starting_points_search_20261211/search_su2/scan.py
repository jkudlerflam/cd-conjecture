"""Generic point scan.  python scan.py FAMILY OUT.jsonl --grid 'p1=a:b:n,p2=...' | --points file.csv(header=param names)
   [--fixed 'DS=0.5'] --Ls 6,8,10 --entL 10 --part i/n
Writes one json line per point: Casimir c for size pairs, velocities, GS momenta/degeneracies, ring-entanglement c."""
import json, argparse, time, itertools
import numpy as np
from core import analyse_point
from families import FAMILIES

ap = argparse.ArgumentParser()
ap.add_argument('family'); ap.add_argument('out'); ap.add_argument('--grid'); ap.add_argument('--points')
ap.add_argument('--fixed', default=''); ap.add_argument('--Ls', default='6,8,10'); ap.add_argument('--entL', type=int, default=0)
ap.add_argument('--part', default='0/1'); ap.add_argument('--nev', type=int, default=3)
a = ap.parse_args()
fam = FAMILIES[a.family]
fixed = {kv.split('=')[0]: float(kv.split('=')[1]) for kv in a.fixed.split(',') if kv}
Ls = [int(x) for x in a.Ls.split(',')]
if a.grid:
    names, axes = [], []
    for g in a.grid.split(','):
        nm, rng = g.split('='); lo, hi, n = rng.split(':')
        names.append(nm); axes.append(np.linspace(float(lo), float(hi), int(n)))
    pts = [dict(zip(names, map(float, p))) for p in itertools.product(*axes)]
else:
    lines = [l.strip() for l in open(a.points) if l.strip()]
    names = lines[0].split(',')
    pts = [dict(zip(names, map(float, l.split(',')))) for l in lines[1:]]
i, n = map(int, a.part.split('/'))
pts = pts[i::n]
for p in pts:
    t = time.time()
    kw = dict(fixed); kw.update(p)
    h, ch = fam(**kw)
    r = analyse_point(h, Ls, a.nev, charges=ch, ent_L=a.entL or None)
    r.update(params=kw, family=a.family, t=time.time() - t)
    if 'ent' in r:
        r['ent'].pop('S', None)
    with open(a.out, 'a') as f:
        f.write(json.dumps(r, default=float) + '\n')
    cs = {k: round(v, 3) for k, v in r.items() if k.startswith('c_')}
    sz = [(s['k0'], s['deg'], round(s['v'], 3)) for s in r['sizes'].values()]
    print(f"{kw} {cs} ent={r.get('ent', {}).get('c', 0):.3f} {sz} t={r['t']:.1f}", flush=True)
