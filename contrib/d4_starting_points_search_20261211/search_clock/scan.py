"""Parameter scans of structured d=4 NN families.  python scan.py FAMILY [Ls]  -> data/scan_FAMILY.jsonl

Each line: family, params, summary (c_cas from consecutive sizes, c_ent per size, v, deg, k0, L*gap).
"""
import sys, json, time
from clib import *
from families import FAMILIES

fam = sys.argv[1]
Ls = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [6, 8]
gen = FAMILIES[fam]
out = open(f'data/scan_{fam}.jsonl', 'a')
for params, h, charges, Qfun in gen():
    t = time.time()
    try:
        res = analyse(h, Ls, nev=3, charges=charges, Qfun=Qfun)
        s = summary(res)
        s['x8'] = res[Ls[-1]]['x']; s['xk8'] = res[Ls[-1]]['xk']
    except Exception as e:  # noqa
        s = dict(error=repr(e))
    s['time'] = round(time.time() - t, 1)
    row = dict(family=fam, params=params, Ls=Ls, **s)
    print(json.dumps(row), flush=True)
    out.write(json.dumps(row, default=float) + '\n'); out.flush()
