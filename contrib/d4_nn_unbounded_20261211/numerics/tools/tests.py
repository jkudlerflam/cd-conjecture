"""Check momentum-sector ED against full dense ED for random bonds."""
import numpy as np, itertools
from ed import Sector, spectrum

def full_H(h, d, L):
    N = d**L; H = np.zeros((N, N), complex)
    for j in range(L):
        j2 = (j+1) % L
        for s in range(N):
            dig = [(s//d**i) % d for i in range(L)]
            ab = dig[j]*d + dig[j2]
            for o in range(d*d):
                v = h[o, ab]
                if v == 0: continue
                dd = list(dig); dd[j] = o//d; dd[j2] = o % d
                s2 = sum(x*d**i for i, x in enumerate(dd))
                H[s2, s] += v
    return H

rng = np.random.default_rng(1)
for d, L in [(2, 6), (3, 5), (4, 4), (2, 7)]:
    A = rng.normal(size=(d*d, d*d)) + 1j*rng.normal(size=(d*d, d*d)); h = A + A.conj().T
    Ef = np.linalg.eigvalsh(full_H(h, d, L))
    Es = np.sort(np.concatenate([Sector(h, d, L, n).lowest(10**6 if d**L < 400 else 10**6) for n in range(L)]))
    print(d, L, len(Ef), len(Es), np.abs(Ef-Es).max())
    # momentum check: T eigenvalue
    H = full_H(h, d, L)
    sec = Sector(h, d, L, 1); w, V = sec.lowest(1, vecs=True); psi = sec.to_full(V[:, 0])
    print('  residual', np.linalg.norm(H@psi - w[0]*psi), 'norm', np.linalg.norm(psi))
# U(1) check with two_xx
from models import two_xx
h, info = two_xx(0.7)
L = 5
Ef = np.linalg.eigvalsh(full_H(h, 4, L))
Es = []
for Q in range(0, 2*L+1):
    for n in range(L):
        Es += list(Sector(h, 4, L, n, info['charges'], Q).lowest(10**6))
print('U1', np.abs(Ef-np.sort(Es)).max())
