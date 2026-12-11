"""selftest: XX chain c=1 (d=2), SU(4) swap c=3 (d=4), Hubbard-like t-J SU(2) d=3 c~2"""
import numpy as np, sys; sys.path.insert(0, '.')
from adv6 import *
# XX on d=2
h = bond_from_moves(2, moves=[((0,1),(1,0),-1.0)])
for L in (12, 14):
    idx = reach([int('01'*(L//2), 2)], h, 2, L, True); H = build(idx, h, 2, L, True)
    w, v = lowest(H, 2); S = ent_profile(v[:,0], idx, 2, L); print('XX', L, len(idx), w[0], chord_c(S, L))
# SU(4) swap on d=4, L=8 sector (2,2,2,2)
P = np.zeros((16,16))
for a in range(4):
    for b in range(4): P[b*4+a, a*4+b] = 1
L = 8
seed = sum(x*4**(L-1-i) for i, x in enumerate([0,1,2,3,0,1,2,3]))
idx = reach([seed], P, 4, L, True); H = build(idx, P, 4, L, True); w, v = lowest(H, 2)
print('SU4', L, len(idx), w, chord_c(ent_profile(v[:,0], idx, 4, L), L))
