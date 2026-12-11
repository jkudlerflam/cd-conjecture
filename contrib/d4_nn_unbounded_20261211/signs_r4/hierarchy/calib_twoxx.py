"""Calibration: two decoupled XX legs with velocity ratio r = J_B/J_A (exact c = 2, Sum c v = (1 + r) * 2).
Open-chain DMRG entanglement fits (velocity-free if converged) and iDMRG FES, r = 1, 0.1, 0.01."""
import sys, json, time
from common import *
from models import two_xx
from dmrg import fdmrg, idmrg_scan, fit_fes
q = [[0, 0], [0, 1], [1, 0], [1, 1]]
L = int(sys.argv[1]) if len(sys.argv) > 1 else 48
for r in [1.0, 0.1, 0.01]:
    h, _ = two_xx(r)
    t0 = time.time()
    init = [0, 3] * (L // 2)  # half filling on each leg
    for chi in [64, 128]:
        E, S, psi = fdmrg(h, 4, L, chi, qloc=q, init=init, sweeps=40)
        print(json.dumps(dict(r=r, L=L, chi=chi, E=E, c_obc=obc_c(S, L), Smid=float(S[L // 2 - 1]), t=time.time() - t0)), flush=True)
    rows, _ = idmrg_scan(h, 4, [16, 24, 32, 48, 64], cell=4, qloc=q, init=[0, 3, 0, 3])
    c, sl = fit_fes(rows)
    print(json.dumps(dict(r=r, fes=c, slopes=sl, xi=[x['xi'] for x in rows], t=time.time() - t0)), flush=True)
