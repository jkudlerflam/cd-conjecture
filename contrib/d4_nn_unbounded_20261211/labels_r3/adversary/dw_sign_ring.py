"""DW3: does the sign of the swap-minus-diagonal kink chain matter on rings?  Compare full spectra of +H and -H,
per content sector, q-flavour chain (incl. vacancy as a flavour where noted).  Own code."""
import numpy as np, sys, itertools
sys.path.insert(0, '.')
import edtools as E
def swapmd(d):
    h = np.zeros((d*d, d*d))
    for a in range(d):
        for b in range(d):
            if a != b: h[d*b+a, d*a+b] = 1
    return h
for d, L in ((3, 6), (3, 7), (4, 6), (4, 7), (3, 8)):
    h = swapmd(d); worst = 0; bad = []
    digs = E._digits(np.arange(d**L), L, d)
    for cnt in itertools.product(range(L+1), repeat=d):
        if sum(cnt) != L or list(cnt) != sorted(cnt, reverse=True): continue
        b = [i for i in range(d**L) if tuple(np.bincount(digs[i], minlength=d)) == cnt]
        H = E.build(h, L, d, b).toarray()
        wp = np.linalg.eigvalsh(H); wm = np.linalg.eigvalsh(-H)
        diff = np.abs(wp - wm).max()
        if diff > 1e-9: bad.append((cnt, round(wp[0], 5), round(wm[0], 5)))
    print('d=%d L=%d ring: sectors where spec(+H) != spec(-H):' % (d, L), bad if bad else 'none')
