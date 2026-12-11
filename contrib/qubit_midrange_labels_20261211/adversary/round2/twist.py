"""Claim B: label-twist stiffness. rho = L * 2 (E(phi)-E(0))/phi^2 for twist vectors on residue densities.
q=1, J2=J, s=1, K=0.  label twist (1,-1,1,-1)/2-type and (1,0,-1,0); charge twist (1,1,1,1)."""
import sys, numpy as np, json
from med import build, low
J = float(sys.argv[1]); out = {}
cases = [(32, (1, 1, 1, 1)), (48, (1, 2, 1, 2)), (64, (2, 2, 2, 2)), (32, (0, 0, 2, 2)), (48, (0, 0, 3, 3)), (64, (0, 0, 4, 4))]
vecs = {'charge': (1, 1, 1, 1), 'lab02': (1, 0, -1, 0), 'lab0123': (1, -1, 1, -1), 'lab01': (1, -1, 0, 0), 'lab23': (0, 0, 1, -1)}
phi = 0.3
for L, c in cases:
    e0 = low(build(1, L, c, 0, J=J, J2=J), 1)[0]
    r = {}
    for nm, v in vecs.items():
        e = low(build(1, L, c, 0, J=J, J2=J, phi=phi * np.array(v, float)), 1)[0]
        r[nm] = L * 2 * (e - e0) / phi ** 2
    out[f'{L}_{c}'] = r
    print(L, c, 'E0', round(e0, 5), {k: round(x, 4) for k, x in r.items()}, flush=True)
json.dump(out, open(f'twist_q1_J{J}.json', 'w'))
