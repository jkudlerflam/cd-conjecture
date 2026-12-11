"""SU(4)-type (U(1)^3-symmetric) bonds on rings L = 4, 8, 12 in the sector n_0 = L/4 (one Cartan charge fixed),
momenta k = 0, +-2pi/L, pi only at L = 12.  python su4sec.py NAME -> data/su4sec_NAME.json"""
import sys, json, time
from clib import *
from families import su4_xxz
B = {'su4': lambda: su4_swap(), 'D0.5': lambda: su4_xxz(0.5), 'D0': lambda: su4_xxz(0.0),
     'Dm0.5': lambda: su4_xxz(-0.5), 'D1.5': lambda: su4_xxz(1.5), 'PS_pi3': lambda: su4_xxz(0.5, np.pi / 3)}
name = sys.argv[1]
t = time.time()
ks = lambda L: None if L < 12 else [0, 1, -1, 6]
res = analyse(B[name](), [4, 8, 12], nev=2, charges=[1, 0, 0, 0], Qfun=lambda L: [L // 4], ks=ks, log=True, entmax=12)
s = summary(res); s['time'] = time.time() - t; s['x12'] = res[12]['x']; s['xk12'] = res[12]['xk']
print(name, s, flush=True)
json.dump(dict(summary=s, res={str(k): v for k, v in res.items()}), open(f'data/su4sec_{name}.json', 'w'), default=float, indent=1)
