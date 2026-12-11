"""Is construction's staggered_example the T1 3-letter trace monoid in a staggered gauge?
Relabel 1<->2 on odd sites; compare OBC/PBC(even L) Krylov components with the T1 structure
{0x~x0 (x=1,2,3), 12~21, 13~31, 23~32}."""
import sys, numpy as np
sys.path.insert(0, '.')
from adv6 import components, digits
def bond_from(classes):
    h = np.zeros((16, 16)); rng = np.random.default_rng(3)
    for cl in classes:
        idx = [int(c, 4) for c in cl]
        for a in idx:
            for b in idx:
                if a < b: h[a, b] = h[b, a] = -rng.uniform(.5, 1.5)
    return h
stag = bond_from([('10','02'),('20','01'),('30','03'),('13','32'),('31','23'),('11','22')])
t1 = bond_from([('01','10'),('02','20'),('03','30'),('12','21'),('13','31'),('23','32')])
for L, pbc in [(8, False), (9, False), (8, True), (10, True)]:
    n1, lab1 = components(stag, 4, L, pbc); n2, lab2 = components(t1, 4, L, pbc)
    D = digits(np.arange(4**L), 4, L).copy()
    odd = D[:, 1::2]; m1 = odd == 1; m2 = odd == 2; odd[m1] = 2; odd[m2] = 1; D[:, 1::2] = odd
    img = (D * 4**(L-1-np.arange(L))).sum(1)
    # partition equality: lab1[x] determines lab2[img[x]] and vice versa
    pairs = set(zip(lab1.tolist(), lab2[img].tolist()))
    print(f'L={L} pbc={pbc}: comps stag {n1}, T1 {n2}, joint {len(pairs)} -> identical partition: {len(pairs)==n1==n2}')
