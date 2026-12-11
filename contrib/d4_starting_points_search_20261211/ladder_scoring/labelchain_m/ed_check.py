"""Open-chain ED (team's labelchain.lc_H, periodic=False) vs our DMRG energies, and content landscape at small L.
usage: python ed_check.py m L x1,x2,...   prints lowest energy per content (up to label permutation)."""
import sys, os, itertools
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../d4_nn_unbounded_20261211/ladders_r2/effective'))
from labelchain import lc_H, lowest
m, L = int(sys.argv[1]), int(sys.argv[2])
for x in [float(v) for v in sys.argv[3].split(',')]:
    A = np.zeros(m); A[0] = x; G = np.ones(m); G[0] = 0
    out = []
    for c in itertools.product(range(L + 1), repeat=m):
        if sum(c) != L or list(c) != sorted(c, reverse=True): continue
        sts, H = lc_H(c, A, G, periodic=False)
        out.append((lowest(H, 1)[0], c))
    out.sort()
    print('x', x, ' '.join('%s:%.6f' % (''.join(map(str, c)) if L < 10 else c, e) for e, c in out[:8]), flush=True)
