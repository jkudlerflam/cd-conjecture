"""Calibration of the c estimators on known d=4 NN chains.  python calib.py NAME  -> data/calib_NAME.json"""
import sys, json, time
from clib import *
def ffhop():
    c = jw_modes(4)
    h = -(c[0].conj().T @ c[2] + c[1].conj().T @ c[3]); return herm(h + h.conj().T)
M = {'two_xx': (lambda: ladder_bond(xxz(2, 0), xxz(2, 0)), [6, 8, 10], 2.0),
     'ff_two_species': (ffhop, [6, 8, 10], 2.0),
     'potts4': (lambda: at_bond(1.0), [6, 8, 10], 1.0),
     'ising2': (lambda: at_bond(0.0), [6, 8, 10], 1.0),
     'at_m05': (lambda: at_bond(-0.5), [6, 8, 10], 1.0),
     'at_05': (lambda: at_bond(0.5), [6, 8, 10], 1.0),
     'su4': (su4_swap, [4, 8, 12], 3.0)}
name = sys.argv[1]
f, Ls, cex = M[name]
t = time.time()
ks = None
if name == 'su4':
    ks = None
res = analyse(f(), Ls, nev=3, ks=ks, log=True) if name != 'su4' else None
if name == 'su4':
    res = analyse(f(), [4, 8], nev=3, log=True)
    r12 = analyse(f(), [12], nev=3, ks=[0, 1, -1, 6, 3, -3], ent=False, log=True)
    res[12] = r12[12]
    a, b = 8, 12
    cv = 6 * (res[a]['e0'] - res[b]['e0']) / (np.pi * (1 / b ** 2 - 1 / a ** 2)); res[12]['c_cas'] = cv / res[12]['v']
s = summary(res); s['exact'] = cex; s['time'] = time.time() - t
print(name, s)
json.dump(dict(summary=s, res={str(k): v for k, v in res.items()}), open(f'data/calib_{name}.json', 'w'), default=float, indent=1)
