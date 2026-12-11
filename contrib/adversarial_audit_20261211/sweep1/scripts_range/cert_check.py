"""Generate lb_linear certificates for killed sets, check them with verify_cert.py AND with an own check that
recomputes each equation by brute force on an explicit finite string (window scan) and the parent elements numerically."""
import sys, itertools
import numpy as np
sys.path.insert(0, '/home/user/cd-conjecture/contrib/qubit_range_shrink_20261211/lowerbound')
from lb_linear import check
from verify_cert import verify

def own(W, r, E, cert, h):
    d = len(W); l = len(W[0]); s = max(E) + 1; m = r - s
    totl = {}; totr = 0
    for coef, (phi, seq, x, z) in cert:
        k0 = (phi - m) // l
        ctx = ([x] if x is not None else [0]) + list(seq) + ([z] if z is not None else [0])  # pad with neighbours
        k0p = k0 - 1
        bits = [b for a in ctx for b in W[a]]; off = -k0p * l
        for t in range(m + 1):
            st = phi - t + off; key = (t, tuple(bits[st:st + r])); totl[key] = totl.get(key, 0) + coef
        nb = list(bits)
        for e in E: nb[phi + e + off] ^= 1
        new = [tuple(nb[k * l:(k + 1) * l]) for k in range(len(ctx))]
        if any(w not in W for w in new): continue
        nw = [W.index(w) for w in new]
        ch = [k for k in range(len(ctx)) if nw[k] != ctx[k]]
        if len(ch) == 1:
            k = ch[0]; totr += coef * (h[ctx[k-1]*d+nw[k], ctx[k-1]*d+ctx[k]] + h[nw[k]*d+ctx[k+1], ctx[k]*d+ctx[k+1]])
        elif len(ch) == 2 and ch[1] == ch[0] + 1:
            k = ch[0]; totr += coef * h[nw[k]*d+nw[k+1], ctx[k]*d+ctx[k+1]]
    return all(abs(float(v)) < 1e-12 for v in totl.values()), abs(totr)

rng = np.random.default_rng(3)
for r, Ws in [(6, ['0001','1001','1101','0101']), (6, ['0010','0110','1110','1010']), (7, ['00001','01001','10001','11001','00101']),
              (8, ['00001','00101','01101','10001','11001','11101','01001']), (8, ['000010','100010','110010','010010'])]:
    W = [tuple(int(c) for c in w) for w in Ws]; d = len(W)
    res = check(W, r, want_cert=True)
    if res is None: print(r, Ws, 'passes'); continue
    if res[0] == 'span': print(r, Ws, 'span', res[1]); continue
    _, E, kind, cert = res
    h = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d))
    if cert is None: print(r, Ws, kind, 'no cert'); continue
    lz, rv = own(W, r, E, cert, h)
    print(r, Ws, 'shape', E, kind, 'cert len', len(cert), 'verify_cert:', verify(W, r, E, cert), 'own: LHS zero', lz, '|RHS(random h)|=%.3g' % rv)
