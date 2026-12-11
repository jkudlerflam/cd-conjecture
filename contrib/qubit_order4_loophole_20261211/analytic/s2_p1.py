"""[numerical] order-2 operator on the blockade space with an order-1 pair jet p1 (one-body counterterms u2,t2,f2 refitted):
the gap-3 two-particle diagonal becomes negative => p1 is inadmissible (P2 would not be the kernel)."""
from tools import *
L=12
for p1 in (0.1, 0.2, 0.1j):
    J = merge(base_jets(1), {1: dict(p=p1)})
    o = hierarchy(L, J, 2, stage1_only=True)
    c, r, res = onebody_fit(L, o['S'][2], o['P'])
    ip = words_index(o['P'])
    d = {g: round(r[ip[two_particle(L,0,g)], ip[two_particle(L,0,g)]].real, 8) for g in (2,3,4,5)}
    print('p1', p1, 'two-body diag of order-2 op by gap:', d, ' min eig', round(np.linalg.eigvalsh(r).min(), 6))
