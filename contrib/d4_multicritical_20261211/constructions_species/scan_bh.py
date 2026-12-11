"""Scan 1: truncated Bose-Hubbard d=4 (occupation <= 3), t=1 (bosonic sqrt factors), on-site U n(n-1)/2, NN V n n.
For each (U,V): band bottoms E_n(K=0) (stoquastic -> minimum at K=0), n = 1..NMAX on a ring of L sites,
energy per particle e_n = E_n/n, binding Delta_n = min_m(E_m + E_{n-m}) - E_n.
Usage: python3 scan_bh.py L NMAX  -> scan_bh_L{L}.npz   (runtime ~ 2 min at L=16, NMAX=7)"""
import sys, time
import numpy as np
from fb import bond, basis

L = int(sys.argv[1]); NMAX = int(sys.argv[2])
Us = np.linspace(-8, 4, 25); Vs = np.linspace(-3, 1, 17)
E = np.zeros((Us.size, Vs.size, NMAX + 1))
t0 = time.time()
for i, U in enumerate(Us):
    for j, V in enumerate(Vs):
        h = bond(t=1.0, U2=U, U3=3 * U, V=V)
        for n in range(1, NMAX + 1):
            E[i, j, n] = basis(L, n).levels(h, 0, 1)[0]
print('time', time.time() - t0)
np.savez(f'scan_bh_L{L}.npz', Us=Us, Vs=Vs, E=E)
