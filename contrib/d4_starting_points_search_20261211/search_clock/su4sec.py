"""SU(4)-type (U(1)^3-symmetric) bonds on rings L = 4, 8, 12 in the sector n_0 = L/4 (one Cartan charge fixed),
momenta k = 0, +-2pi/L, pi only at L = 12.  python su4sec.py NAME -> data/su4sec_NAME.json"""
import sys, json, time
from clib import *
from families import su4_xxz
B = {'su4': lambda: su4_swap(), 'D0.5': lambda: su4_xxz(0.5), 'D0': lambda: su4_xxz(0.0),
     'Dm0.5': lambda: su4_xxz(-0.5), 'D1.5': lambda: su4_xxz(1.5), 'PS_pi3': lambda: su4_xxz(0.5, np.pi / 3)}
name = sys.argv[1]
if name == 'su4_addon':
    # SU(4) point: L=12 sectors n=0,+-1,6 already in data/su4sec_su4.json; add n=5 for the velocity
    d = json.load(open('data/su4sec_su4.json'))
    sec = Sector(su4_swap(), 4, 12, 5, [1, 0, 0, 0], 3); w = sec.lowest(2, tol=1e-9)
    r8, r12 = d['res']['8'], d['res']['12']
    v = 12 * (w[0] - r12['E0']) / (2 * np.pi)
    cv = 6 * (r8['e0'] - r12['e0']) / (np.pi * (1 / 144 - 1 / 64))
    d['res']['12']['v'] = v; d['res']['12']['c_cas'] = cv / v; d['res']['12']['E_n5'] = list(w)
    print('SU(4) L=12: v=', v, 'c_cas(8,12)=', cv / v)
    json.dump(d, open('data/su4sec_su4.json', 'w'), default=float, indent=1); sys.exit()
t = time.time()
ks = lambda L: None if L < 12 else [6, 5]   # GS at k=pi for L=12 (checked for the SU(4) point); n=7 equals n=5 by reflection
res = analyse(B[name](), [4, 8, 12], nev=2, charges=[1, 0, 0, 0], Qfun=lambda L: [L // 4], ks=ks, log=True, entmax=12)
s = summary(res); s['time'] = time.time() - t; s['x12'] = res[12]['x']; s['xk12'] = res[12]['xk']
print(name, s, flush=True)
json.dump(dict(summary=s, res={str(k): v for k, v in res.items()}), open(f'data/su4sec_{name}.json', 'w'), default=float, indent=1)
