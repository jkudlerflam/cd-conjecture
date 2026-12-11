"""Coarse scan of the SU(2)-invariant spin-3/2 NN sphere.
h = cos th cos ph (S.S) + sin th cos ph (S.S)^2 + sin ph (S.S)^3.
For each point: Sz=0 ring ED at sizes Ls (all momenta, nev levels), Casimir c for consecutive pairs and the (L, L+4)
pairs, velocity from the lowest level at k0 +- 2pi/L, ring entanglement c at ent_L.
python scan_sphere.py OUT.jsonl --nth 24 --nph 13 --Ls 6,8 --entL 8 [--part i/n]
"""
import sys, json, argparse, time
import numpy as np
from core import bond_angles, analyse_point, lam_of_bond

ap = argparse.ArgumentParser()
ap.add_argument('out'); ap.add_argument('--nth', type=int, default=24); ap.add_argument('--nph', type=int, default=13)
ap.add_argument('--Ls', default='6,8'); ap.add_argument('--entL', type=int, default=8)
ap.add_argument('--part', default='0/1'); ap.add_argument('--points', default=None, help='file with th,ph per line')
ap.add_argument('--nev', type=int, default=3)
a = ap.parse_args()
Ls = [int(x) for x in a.Ls.split(',')]
if a.points:
    pts = [tuple(map(float, l.split(','))) for l in open(a.points) if l.strip()]
else:
    pts = []
    for ph in np.linspace(-np.pi / 2, np.pi / 2, a.nph):
        nth = a.nth if abs(abs(ph) - np.pi / 2) > 1e-9 else 1
        for th in np.arange(nth) * 2 * np.pi / a.nth:
            pts.append((th, ph))
i, n = map(int, a.part.split('/'))
pts = pts[i::n]
done = set()
try:
    for l in open(a.out):
        r = json.loads(l); done.add((round(r['th'], 6), round(r['ph'], 6)))
except FileNotFoundError:
    pass
for th, ph in pts:
    if (round(th, 6), round(ph, 6)) in done:
        continue
    t = time.time()
    h = bond_angles(th, ph)
    r = analyse_point(h, Ls, a.nev, ent_L=a.entL)
    r.update(th=th, ph=ph, lam=lam_of_bond(h).tolist(), t=time.time() - t)
    if 'ent' in r:
        r['ent'].pop('S', None)
    with open(a.out, 'a') as f:
        f.write(json.dumps(r, default=float) + '\n')
    cs = {k: round(v, 3) for k, v in r.items() if k.startswith('c_')}
    print(f"th={th:.3f} ph={ph:.3f} {cs} ent={r.get('ent',{}).get('c',0):.3f} t={r['t']:.1f}", flush=True)
