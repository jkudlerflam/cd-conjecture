"""Production OBC DMRG for one (q, L, composition, J) point; chi ladder reusing the MPS.
usage: python prod.py q L comp(e.g. 4444) J [chis=64,128,200] [J2 or Js override] -> runs/q{q}_L{L}_c{comp}_J{J}_s{seed}_x{max(chis)}.json"""
import sys, json, time, os
import numpy as np
from wmps import run
q, L = int(sys.argv[1]), int(sys.argv[2]); comp = tuple(int(x) for x in sys.argv[3].split(','))
J = float(sys.argv[4]); chis = tuple(int(x) for x in (sys.argv[5] if len(sys.argv) > 5 else '64,128,200').split(','))
seed = int(sys.argv[6]) if len(sys.argv) > 6 else 0
kw = dict(J=J, J2=J) if q == 1 else dict(J=J, Js=J)
os.makedirs('runs', exist_ok=True)
fn = f"runs/q{q}_L{L}_c{''.join(map(str, comp)) if max(comp) < 10 else '-'.join(map(str, comp))}_J{J}_s{seed}_x{max(chis)}.json"
t0 = time.time()
out, psi, _ = run(q, L, comp, chis=chis, sweeps=10, seed=seed, **kw)
for r in out:
    print(q, L, comp, J, 'chi', r['chi'], 'E', round(r['E'], 7), 'trunc', r['trunc'], 'Smax', round(max(r['S']), 4), flush=True)
json.dump(dict(q=q, L=L, comp=comp, J=J, kw=kw, sec=round(time.time() - t0, 1), res=out), open(fn, 'w'))
print('sec', round(time.time() - t0, 1), flush=True)
