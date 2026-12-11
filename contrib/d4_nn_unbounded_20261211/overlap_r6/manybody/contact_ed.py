"""ED test of the contact prediction (contact.py): like overlaps cost U + dV (r = 1..s-1), unlike U.
Squeezed XXZ prediction: ferromagnetic (demixed, fully polarised) ground state once Gamma/J < -2.
usage: python contact_ed.py s U Lsq N dV [dV...]  -> E0 in every content sector (N-k, k)"""
import sys, json, numpy as np
from rods import *
s = int(sys.argv[1]); U = float(sys.argv[2]); Lsq, N = int(sys.argv[3]), int(sys.argv[4])
L = Lsq + (s - 1) * N
for dV in map(float, sys.argv[5:]):
    Vl = np.array([U] + [U + dV] * (s - 1)); E = {}
    for k in range(N // 2 + 1):
        sec = Sector(L, (N - k, k)); E[k] = float(lowest(hamiltonian(sec, s, U, Vlike=Vl), 1)[0][0])
    rec = dict(s=s, U=U, L=L, N=N, dV=dV, E={str(k): v for k, v in E.items()}, gs_k=min(E, key=E.get))
    print(json.dumps(rec), flush=True)
    open('data/contact_ed.jsonl', 'a').write(json.dumps(rec) + '\n')
