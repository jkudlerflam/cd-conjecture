"""Phase-separation test with the independent ED (adversary/round2/med.py): ground energy at fixed N and composition
vs ring length L. A uniform liquid has E(N,L) -> rising toward 0 as L grows (dilution); a bound droplet has E
independent of L.  Also E(N) at fixed L (compressibility sign)."""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'adversary', 'round2'))
import numpy as np, med
out = []
t0 = time.time()
for q, comp, Ls, J in [(1, (1, 1, 1, 1), (24, 32, 40, 48, 64, 80), 0.25), (1, (1, 1, 1, 1), (24, 32, 40, 48, 64, 80), 0.1),
                       (3, (1, 1, 1), (18, 27, 36, 45, 54, 72), 0.25), (3, (1, 1, 2), (24, 36, 48, 60), 0.25),
                       (1, (1, 1, 1, 0), (24, 32, 48, 64, 96), 0.25), (1, (2, 2, 1, 1), (32, 48, 64), 0.25)]:
    for L in Ls:
        t = 128 / 3 if q == 3 else 1.0; P = L // (4 if q == 1 else 3)
        kw = dict(J=J, J2=J) if q == 1 else dict(J=J, Js=J, dV={8: 0.})
        e = min(med.low(med.build(q, L, comp, k, **kw), 1)[0] for k in range(P // 2 + 1)) / t
        out.append(dict(q=q, comp=comp, L=L, J=J, E=float(e)))
        print(q, comp, 'J', J, 'L', L, 'E %.6f' % e, round(time.time() - t0), flush=True)
json.dump(out, open('psep.json', 'w'), indent=0)
