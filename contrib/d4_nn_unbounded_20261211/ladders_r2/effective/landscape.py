"""Content landscape: lowest energy (over T^m momenta) per residue content at fixed N.
usage: python3 landscape.py m L N 'json pars (units of t)' [kmax] [contents e.g. 033,123]"""
import sys, json, time, numpy as np
from lad import Model, cyc_reps, params
m, L, N = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
pars = json.loads(sys.argv[4]) if len(sys.argv) > 4 else {}
t = params(m, pars.get('kappa'))['t']
kw = {k: (v * t if k in ('tau', 'W', 'Vp', 'Vm', 'X', 'lam_like', 'lam_un') else v) for k, v in pars.items()}
if 'C' in kw: kw['C'] = [c * t for c in kw['C']]
if 'Cdir' in kw: kw['Cdir'] = {int(d): v * t for d, v in kw['Cdir'].items()}
M = Model(m, L, **kw)
ks = range(L // m) if len(sys.argv) <= 5 else range(int(sys.argv[5]) + 1)
res = []
conts = cyc_reps(N, m) if len(sys.argv) <= 6 else [tuple(int(ch) for ch in w) for w in sys.argv[6].split(',')]
for c in conts:
    t0 = time.time()
    best = (np.inf, None, 0)
    for k in ks:
        e = M.levels(c, k, k=1)
        if len(e) and e[0] < best[0]: best = (e[0], k, len(M.basis(c, k)[0]))
    res.append((best[0] / t, c, best[1], best[2]))
    print('  ', c, '%.6f' % (best[0] / t), 'k', best[1], 'dim', best[2], '%.1fs' % (time.time() - t0), flush=True)
res.sort()
print('m %d L %d N %d pars %s' % (m, L, N, json.dumps(pars)))
for e, c, k, d in res:
    print(''.join(map(str, c)), '%.6f' % e, 'k', k)
