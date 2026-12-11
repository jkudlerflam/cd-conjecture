"""Open-chain DMRG of the literal d = 4 SU(n) t-J bond (candidates/r4_hier_tJ.py) vs J/t: energy, S(l), c fit,
and the bond-dimension dependence (does a velocity hierarchy bias finite-chi entanglement?).
usage: python dmrg_tJ.py n L rho J1,J2,... chi1,chi2,..."""
import sys, json, time
from common import *
from dmrg import fdmrg
import r4_hier_tJ as m
n = int(sys.argv[1]); L = int(sys.argv[2]); rho = float(sys.argv[3])
Js = [float(x) for x in sys.argv[4].split(',')]; chis = [int(x) for x in sys.argv[5].split(',')]
N = int(round(rho * L)); N -= N % n
q = m.charges(n)
# initial product state: labels cycled, holes spread
init = [0] * L
pos = np.round(np.linspace(0, L - 1, N)).astype(int)
for i, p in enumerate(pos):
    init[p] = 1 + (i % n)
for J in Js:
    h = m.bond(n, J)
    psi = None
    for chi in chis:
        t0 = time.time()
        E, S, psi = fdmrg(h, 4, L, chi, qloc=q, init=init if psi is None else None, psi=psi, sweeps=60,
                          chi_ramp={0: chi})
        print(json.dumps(dict(n=n, L=L, N=N, J=J, chi=chi, E=E, c_obc=obc_c(S, L), S=[float(x) for x in S],
                              t=time.time() - t0)), flush=True)
