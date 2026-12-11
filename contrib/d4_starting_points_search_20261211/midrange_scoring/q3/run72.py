"""L=72 (N=12) ring ED, selected partitions, k=0, lowest 2 levels.  usage: python run72.py L J1,J2 c1 c2 ... (c like 6,3,3)
optional label twist 'tw' : phi=0.2 along (0,1,-1) and (1,-1,0)  -> data/ed72_L{L}.json"""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from red128 import Sector
L = int(sys.argv[1]); Js = [float(x) for x in sys.argv[2].split(',')]
comps = [tuple(int(y) for y in a.split(',')) for a in sys.argv[3:] if a != 'tw']; tw = 'tw' in sys.argv
out = f'data/ed72_L{L}.json'
rec = json.load(open(out)) if os.path.exists(out) else dict(L=L, E={}, dim={}, twist={})
t0 = time.time()
for c in comps:
    k = ''.join(map(str, c)) if max(c) < 10 else ','.join(map(str, c))
    S = Sector(L, c, verbose=True); rec['dim'][k] = S.n
    for J in Js:
        w, v = S.levels(J, k=2, tol=1e-9)
        rec['E'].setdefault(str(J), {})[k] = [float(x) for x in w]
        print(L, c, J, w, '%.0fs' % (time.time() - t0), flush=True)
        json.dump(rec, open(out, 'w'))
        if tw:
            for d in [(0, 1, -1), (1, -1, 0)]:
                e = S.levels(J, phi=0.2 * np.array(d, float), k=1, v0=v.astype(complex), tol=1e-9)[0][0]
                rec['twist'].setdefault(str(J), {}).setdefault(k, {})[str(d)] = float(e)
                print('  twist', d, e, 'L*C', L * 2 * (e - w[0]) / 0.04, '%.0fs' % (time.time() - t0), flush=True)
                json.dump(rec, open(out, 'w'))
    del S
