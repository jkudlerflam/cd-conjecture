import numpy as np, sys, itertools
sys.path.insert(0, '.')
import edtools as E, scipy.sparse.linalg as sla
from dw_potts_check import bond, ent_half
h, d = bond(4, 'potts', +1)

h, d = bond(4, 'shift', +1)
def sec(L, cnt):
    return [b for b in range(d**L) if tuple(np.bincount([(b//d**k)%d for k in range(L)], minlength=3)) == cnt]
for L in (6, 9):
    res = {}
    for cnt in itertools.product(range(L+1), repeat=3):
        if sum(cnt) != L or list(cnt) != sorted(cnt, reverse=True): continue
        H = E.build(h, L, d, sec(L, cnt)); res[cnt] = E.lowest(H, 2)
    print(L, sorted((round(v[0], 6), c) for c, v in res.items())[:4])
S = {}
for L in (6, 9, 12):
    b = sec(L, (L//3,)*3); H = E.build(h, L, d, b)
    w, v = sla.eigsh(H, k=3, which='SA', tol=1e-12); o = np.argsort(w)
    print(L, 'lowest in balanced', w[o])
    psi = np.zeros(d**L); psi[b] = v[:, o[0]]; S[L] = ent_half(psi, d, L, L//2)
print('S', S, 'c_half(9->12)=', 3*(S[12]-S[9])/np.log(12/9), ' c(6->12)', 3*(S[12]-S[6])/np.log(2))
