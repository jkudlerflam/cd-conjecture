"""Sanity: ring_local reproduces micro.ring for the NN bond (micro's bond index is 2*n_left+n_right,
ours is n_left + 2*n_right), and heff_H reproduces effective.heff."""
import time, numpy as np
from rmicro import *
import effective
L = 13
perm = [0, 2, 1, 3]
h = micro.bond4(v=0.3, u=0.2, t=0.4+0.1j, p=0.5j, f=0.2, a=0.7, b=-0.3j)
print('ring diff', maxabs(micro.ring(L, h) - ring_local(L, h[np.ix_(perm, perm)])))
# hop convention check: micro t moves a particle left->right with amplitude t:  b_j b^dag_{j+1}
print('t-term check', np.allclose(micro.bond4(t=1.)[np.ix_(perm, perm)], term(2, 1., {0: 'A', 1: 'C'})))
for q in (1, 3):
    t0 = time.time()
    w, hh, A, B, info = heff_H(lambda e: build(L, default_jets(q), {}, 8, e), 8)
    w2, hh2, *_ = effective.heff(L, default_jets(q), 8, check_quadratic=False)
    print('q', q, 'heff diff', max(maxabs(a - b) for a, b in zip(hh, hh2)), 'time', time.time() - t0)
