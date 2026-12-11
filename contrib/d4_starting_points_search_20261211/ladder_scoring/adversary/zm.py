"""Zero modes of the label (1<->2) and charge modes: E(cont), E(cont +- label move), twisted E.  Appends JSON to data/zm.jsonl
usage: python3 zm.py L N [V] [phis comma] [nocharge]"""
import sys, json, time, numpy as np
from ladk import Sector
L, N = int(sys.argv[1]), int(sys.argv[2]); V = float(sys.argv[3]) if len(sys.argv) > 3 else -2.2
phis = [float(x) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 else [0.25]
docharge = 'nocharge' not in sys.argv
h = N // 2
rec = dict(L=L, N=N, V=V)
def E(c, phi=(0, 0, 0), nev=1):
    t0 = time.time(); S = Sector(L, c, V=V); e = S.levels(nev, phi=phi)
    print(c, phi, 'dim', S.D, ' '.join('%.9f' % x for x in e), 'build %.0fs tot %.0fs' % (S.tb, time.time() - t0), flush=True)
    return [float(x) for x in e], S.D
e0, D0 = E((0, h, h), nev=3); rec['E0'] = e0; rec['dim'] = D0
rec['E_move'] = E((0, h + 1, h - 1))[0][0]
rec['Delta_s'] = 2 * (rec['E_move'] - e0[0])
rec['twist_s'] = {}
for p in phis:
    rec['twist_s'][p] = E((0, h, h), phi=(0, p, -p))[0][0]
if docharge:
    rec['E_plus'] = E((0, h + 1, h + 1))[0][0]
    rec['E_minus'] = E((0, h - 1, h - 1))[0][0] if h > 1 else E((0, 0, 0))[0][0]
    rec['twist_c'] = E((0, h, h), phi=(0, phis[0], phis[0]))[0][0]
if 'twc' in sys.argv:
    rec['twist_c'] = E((0, h, h), phi=(0, phis[0], phis[0]))[0][0]
open('data/zm.jsonl', 'a').write(json.dumps(rec) + '\n')
print(rec)
