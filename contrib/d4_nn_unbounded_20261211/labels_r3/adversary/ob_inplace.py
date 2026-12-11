"""OB0 correction: label-blind in-place exchange.  SU(n) Heisenberg J*P (J>0), amplitude +J for EVERY pair (like
pairs: diagonal +J) is label-blind, passes the cycle (sign-gauge) test in every content sector on open chains, and is
antiferromagnetic.  Own code (hubbard_sign.sign_free BFS)."""
import numpy as np, sys, itertools
sys.path.insert(0, '.')
import edtools as E
from hubbard_sign import sign_free
for n, L in ((3, 6), (4, 6)):
    P = np.zeros((n*n, n*n))
    for a in range(n):
        for b in range(n): P[n*b+a, n*a+b] = 1
    digs = E._digits(np.arange(n**L), L, n); out = []
    for cnt in itertools.product(range(L+1), repeat=n):
        if sum(cnt) != L or list(cnt) != sorted(cnt, reverse=True): continue
        b = [i for i in range(n**L) if tuple(np.bincount(digs[i], minlength=n)) == cnt]
        H = E.build(P, L, n, b, pbc=False)
        out.append((cnt, sign_free(H), round(E.lowest(H, 1)[0], 4)))
    print('SU(%d) J*P OBC L=%d:' % (n, L), out)
