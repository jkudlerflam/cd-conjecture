"""1D cuts through the SU(4) point of the spin-3/2 family, lam = (-1,1,-1,1) + t*delta.
Writes data/cuts_su4.jsonl.  Ls 4,6,8 (period-4 pair (4,8)); ent at L=8."""
import json, numpy as np, time
from core import bond_lam, analyse_point
dirs = {'d0': [1, 0, 0, 0], 'd2': [0, 0, 1, 0], 'd13': [0, -1, 0, 1]}
with open('data/cuts_su4.jsonl', 'a') as f:
    for name, d in dirs.items():
        for t in np.linspace(-1.0, 1.0, 17):
            lam = np.array([-1, 1, -1, 1.]) + t * np.array(d)
            r = analyse_point(bond_lam(lam), (4, 6, 8), 3, ent_L=8)
            r.update(dir=name, t=float(t), lam=lam.tolist()); r['ent'].pop('S', None)
            f.write(json.dumps(r, default=float) + '\n'); f.flush()
            s = r['sizes']
            print(name, f'{t:+.2f}', 'k0', [s[L]['k0'] for L in s], 'v8', round(s[8]['v'], 3), 'Lgap8', round(s[8]['Lgap'], 3),
                  'c48', round(r['c_4_8'], 2), 'ent8', round(r['ent']['c'], 2), flush=True)
