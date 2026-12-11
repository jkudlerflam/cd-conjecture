# Independent rebuild of B1: phi (domain, 3-site) ring model in N-kink sector vs union over k of NN kink (s) model
# with Z_q twist on wrap bond. Own code, own move rules from README text.
import numpy as np, itertools
def phi_moves(q, kind, a, b, c):
    k = (a != b) + (b != c)
    if kind == 'shift':
        b2 = (a + c - b) % q; return [b2] if b2 != b else []
    return [x for x in range(q) if x != b and (a != x) + (x != c) == k]
def phiH(q, L, N, kind, t, lam, sg):
    cs = [c for c in itertools.product(range(q), repeat=L) if sum(c[j] != c[(j+1) % L] for j in range(L)) == N]
    ix = {c: i for i, c in enumerate(cs)}; H = np.zeros((len(cs),)*2)
    for i, c in enumerate(cs):
        for j in range(L):
            a, b, cc = c[j-1], c[j], c[(j+1) % L]; amp = t if (a != b) + (b != cc) == 1 else lam
            for b2 in phi_moves(q, kind, a, b, cc):
                n = list(c); n[j] = b2; H[ix[tuple(n)], i] += sg*amp
    return H
def sH(q, L, N, kind, t, lam, sg, k):
    cs = [c for c in itertools.product(range(q), repeat=L) if sum(x != 0 for x in c) == N and sum(c) % q == 0]
    ix = {c: i for i, c in enumerate(cs)}; H = np.zeros((len(cs),)*2, complex); w = np.exp(2j*np.pi/q)
    for i, c in enumerate(cs):
        for j in range(L):   # bond (j, j+1) of s = phi-site j+1
            j2 = (j+1) % L; x, y = c[j], c[j2]
            # phi-site between bonds j and j2 has left neighbour difference x and right y; move b->b+d : x->x+d, y->y-d
            a, b = 0, x; cc = (x + y) % q          # local phi (a,b,c) up to offset
            amp = t if (a != b) + (b != cc) == 1 else lam
            for b2 in phi_moves(q, kind, a, b, cc):
                d = (b2 - b) % q; n = list(c); n[j] = (x+d) % q; n[j2] = (y-d) % q
                ph = w**(k*d) if j2 == 0 else 1     # move of phi_0 shifts global offset
                H[ix[tuple(n)], i] += sg*amp*ph
    return H
worst = 0
for kind in ('potts', 'shift'):
    for q, L, N in ((4, 7, 3), (4, 7, 5), (5, 6, 3), (3, 7, 3), (4, 6, 5)):
        for sg in (1, -1):
            ep = np.linalg.eigvalsh(phiH(q, L, N, kind, 1.0, 0.37, sg))
            es = np.sort(np.concatenate([np.linalg.eigvalsh(sH(q, L, N, kind, 1.0, 0.37, sg, k)) for k in range(q)]))
            err = np.abs(ep - es).max() if len(ep) == len(es) else np.inf
            worst = max(worst, err); print(kind, q, L, N, sg, len(ep), len(es), '%.1e' % err)
print('worst', worst)
