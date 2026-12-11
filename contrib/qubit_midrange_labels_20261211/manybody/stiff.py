"""Label ('spin') stiffness from a complex exchange phase.  Gauge U=exp(i phi Phi), Phi=#pairs
(i<j in the residue word) with w_j = w_i - 1 (q=1) [w_j = w_i + 1 (q=3)], removes the phase of J
in the bulk; at the cut species a gets twist exp(i phi (N_{a+1}-N_{a-1})) (q=1).  In the
two-residue ground composition (n,n) this is a relative (spin) twist theta = n*phi.
dE(theta) = E(theta)-E(0) ~ rho_s theta^2 / L if the label-imbalance mode is gapless,
exponentially small in L if it is gapped.
Usage: python stiff.py q L comp ratio J1,J2 theta1,theta2 kmax"""
import sys, json
import numpy as np
from scipy.sparse.linalg import eigsh
from model import *
q, L = int(sys.argv[1]), int(sys.argv[2]); c = tuple(int(x) for x in sys.argv[3])
ratio = None if sys.argv[4] == 'None' else float(sys.argv[4])
Js = [float(x) for x in sys.argv[5].split(',')]; ths = [float(x) for x in sys.argv[6].split(',')]
kmax = int(sys.argv[7]); p = params(q); t = p['t']; m = p['m']; P = L // m
n = sorted(c)[-1]; reps = enum_reps(L, m, sum(c), c); out = {}
ks = sorted(set([k % P for k in range(-kmax, kmax + 1)]))
def e0(H):
    return np.linalg.eigvalsh(H.toarray())[0] if H.shape[0] <= 1500 else eigsh(H, k=1, which='SA', tol=1e-10)[0][0]
for th in [0.0] + ths:
    phi = th / n
    blocks = [parts(q, L, c, k, ratio=ratio, reps=reps, phase=np.exp(1j * phi)) for k in ks]
    for J in Js:
        out[f'th{th}_J{J}'] = min(e0(H0 + J * t * X) for H0, X in blocks) / t
for J in Js:
    for th in ths:
        d = out[f'th{th}_J{J}'] - out[f'th0.0_J{J}']
        print(q, L, c, 'J', J, 'theta', round(th, 3), 'dE', round(d, 6), 'L*dE', round(L * d, 4), flush=True)
json.dump(out, open(f'stiff_q{q}_L{L}_{sys.argv[3]}_r{ratio}.json', 'w'), indent=1)
