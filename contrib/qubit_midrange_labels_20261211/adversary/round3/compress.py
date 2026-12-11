"""Round-3 adversary: compressibility test of the equal-contact weak-exchange word model (med.py, PBC ED).
E0(N) at fixed L, minimised over compositions and T^m momenta. Negative second difference => negative
compressibility (uniform state unstable to phase separation / droplet formation).
usage: python compress.py q L J Nmax"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'round2'))
import med
q, L, J, Nmax = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
m = med.PAR[q]['m']; t = med.PAR[q]['t']
out = {}
for N in range(1, Nmax + 1):
    best = (np.inf, None)
    for c in med.comps(N, m):
        if N > 1 and c != tuple(sorted(c)) and q == 1 and False: pass
        e = min(med.low(med.build(q, L, c, k, J=J, J2=(J if q == 1 else 0.), Js=J), 1)[0] for k in range(L // m)) / t
        if e < best[0]: best = (e, c)
    out[N] = dict(E=float(best[0]), comp=best[1]); print(N, out[N], flush=True)
E = np.array([out[N]['E'] for N in range(1, Nmax + 1)])
d2 = E[2:] + E[:-2] - 2 * E[1:-1]
print('second differences (N=2..Nmax-1):', np.round(d2, 4))
json.dump(dict(q=q, L=L, J=J, E={k: v for k, v in out.items()}, d2=d2.tolist()),
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'compress_q{q}_L{L}_J{J}.json'), 'w'), indent=1)
