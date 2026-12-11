#!/usr/bin/env python3
"""Single odd excursion on an XX ring (setting of sweep5 jw_ring.py: L=5, defect at x=2).
Spin word  Tr[e^{-(b-t2)H} s+_x e^{-(t2-t1)H'} s-_x e^{-t1 H}]  (H' = H minus the bonds at x)
vs the parity-sector fermionic word with ONE fixed twist per sector (time-0 parity sigma):
  sum_sigma Tr[P_sigma e^{-(b-t2)H_F(sigma)} c+_x e^{-(t2-t1)H'_F(sigma)} c_x e^{-t1 H_F(sigma)}].
Also: two linked odd excursions at x1, x2 (t1 < t3 < t2 < t4), both spatial orders."""
import numpy as np
from scipy.linalg import expm
L = 5; I = np.eye(2); Z = np.diag([1., -1]); sp = np.array([[0, 1], [0, 0.]]); sm = sp.T; n1 = np.diag([0, 1.])
def op(o, i):
    out = np.eye(1)
    for j in range(L): out = np.kron(out, o if j == i else I)
    return out
def s_lt(x):
    out = np.eye(2 ** L)
    for j in range(x): out = out @ op(Z, j)
    return out
P = s_lt(L); c = [s_lt(x) @ op(sp, x) for x in range(L)]  # annihilators (sp: occupied -> empty)
sm, sp = sp, sm  # from here on: sm = annihilator a, sp = a^dagger in the spin words
mu = 0.3
def Hspin(excl):
    H = mu * sum(op(n1, i) for i in range(L) if i not in excl)
    for i in range(L):
        j = (i + 1) % L
        if i in excl or j in excl: continue
        H -= op(sp, i) @ op(sm, j) + op(sp, j) @ op(sm, i)
    return H
def HF(excl, sig):
    H = mu * sum(op(n1, i) for i in range(L) if i not in excl)
    for i in range(L):
        j = (i + 1) % L
        if i in excl or j in excl: continue
        hop = c[i].T @ c[j] + c[j].T @ c[i]
        H -= hop if j != 0 else -sig * hop   # spin closing bond = -P * fermion closing bond
    return H
E = lambda u, H: expm(-u * H)
b, t1, t2 = 3.0, 0.7, 2.2; x = 2
spin = np.trace(E(b - t2, Hspin([])) @ op(sp, x) @ E(t2 - t1, Hspin([x])) @ op(sm, x) @ E(t1, Hspin([])))
ferm = sum(np.trace(0.5 * (np.eye(2 ** L) + s * P) @ E(b - t2, HF([], s)) @ c[x].T @ E(t2 - t1, HF([x], s)) @ c[x] @ E(t1, HF([], s))) for s in (1, -1))
print('single excursion: spin %.12f  parity-sector fermion %.12f  diff %.1e' % (spin, ferm, abs(spin - ferm)))
# straddling time 0: excursion over [t2, b) U [0, t1): word s-_x(t1) ... s+_x(t2) with H' outside
spin0 = np.trace(E(b - t2, Hspin([x])) @ op(sm, x) @ E(t2 - t1, Hspin([])) @ op(sp, x) @ E(t1, Hspin([x])))
ferm0 = sum(np.trace(0.5 * (np.eye(2 ** L) + s * P) @ E(b - t2, HF([x], s)) @ c[x] @ E(t2 - t1, HF([], s)) @ c[x].T @ E(t1, HF([x], s))) for s in (1, -1))
print('excursion straddling tau=0: spin %.12f  fermion(sector=code parity at 0) %.12f  diff %.1e' % (spin0, ferm0, abs(spin0 - ferm0)))
# two linked excursions: x1 at [ta,tc], x2 at [tb,td], ta<tb<tc<td
ta, tb, tc, td = 0.4, 1.1, 1.9, 2.6
for x1, x2 in ((1, 3), (3, 1)):
    seg = lambda ex: (Hspin(ex), ex)
    def word(Hf, A1, A2, B1, B2):
        return (E(b - td, Hf([])) @ B2 @ E(td - tc, Hf([x2])) @ B1 @ E(tc - tb, Hf([x1, x2])) @ A2 @ E(tb - ta, Hf([x1])) @ A1 @ E(ta, Hf([])))
    sw = np.trace(word(Hspin, op(sm, x1), op(sm, x2), op(sp, x1), op(sp, x2)))
    fw = sum(np.trace(0.5 * (np.eye(2 ** L) + s * P) @ word(lambda ex: HF(ex, s), c[x1], c[x2], c[x1].T, c[x2].T)) for s in (1, -1))
    print('linked pair x1=%d x2=%d: spin %.10f  fermion op-product %.10f  ratio %.6f' % (x1, x2, sw, fw, fw / sw))
# convention check (no defect): sum_sigma Tr[P_sigma e^{-b H_F(sigma)}] vs Tr e^{-b H}
print('convention check:', np.trace(E(b, Hspin([]))), sum(np.trace(0.5 * (np.eye(2 ** L) + s * P) @ E(b, HF([], s))) for s in (1, -1)))
print('||H_spin - H_F(P)|| on sectors:', max(np.abs(0.5 * (np.eye(2 ** L) + s * P) @ (Hspin([]) - HF([], s))).max() for s in (1, -1)))
print('||s H_F(x;-s) s - H_F(x;s)||:', max(np.abs(s_lt(x) @ HF([x], -s) @ s_lt(x) - HF([x], s)).max() for s in (1, -1)))
