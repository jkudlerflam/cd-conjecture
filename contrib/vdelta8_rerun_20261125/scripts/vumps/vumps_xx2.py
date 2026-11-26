#!/usr/bin/env python3
"""c = 2 control for the C177 infinite-chain code (vumps.py unchanged): two decoupled XX legs on the odd and even sites,
H = -sum (Sp_j Sm_{j+2} + h.c.) - mu sum n_j (n = down spin), the C190 'xx2' control, at its mu (density 0.196 per site),
or one XX leg (legs=1, hop between neighbours) as the c = 1 control.  Same settings as the F8 run (damped, 2-site cell, 800 its).
usage: python vumps_xx2.py legs mu out.json state.npz chi chi ..."""
import sys, os, json, time
import numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import vumps as V
legs, mu, out, npz = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3], sys.argv[4]
chis = [int(x) for x in sys.argv[5:]]
I = np.eye(2, dtype=complex); SP = np.array([[0, 1], [0, 0]], complex); SM = SP.T.copy(); N = np.diag([0, 1]).astype(complex)
if legs == 2:
    D = 6; W = np.zeros((D, D, 2, 2), complex)
    W[0, 0] = I; W[5, 5] = I; W[0, 1] = SP; W[0, 2] = SM; W[1, 3] = I; W[2, 4] = I; W[3, 5] = -SM; W[4, 5] = -SP; W[0, 5] = -mu * N
else:
    D = 4; W = np.zeros((D, D, 2, 2), complex)
    W[0, 0] = I; W[3, 3] = I; W[0, 1] = SP; W[0, 2] = SM; W[1, 3] = -SM; W[2, 3] = -SP; W[0, 3] = -mu * N
Ws = [W.copy(), W.copy()]
data = dict(legs=legs, mu=mu, results=[]); t0 = time.time()


def on_chi(psi, rec):
    rec['time_s'] = time.time() - t0
    lam = V.transfer_spectrum(psi, nev=12); rec['lam'] = [[float(z.real), float(z.imag)] for z in lam]
    mag = V.local_expect(psi, [V.PAULI[0], V.PAULI[1], V.PAULI[2]]); rec['mag'] = mag.tolist()
    rec['n'] = [float((1 - mag[2, k]) / 2) for k in range(psi.n)]
    data['results'].append(rec); json.dump(data, open(out, 'w'), default=float)
    print(f"legs={legs} chi={rec['chi']} e={rec['e']:.12f} err={rec['err']:.1e} it={rec['iters']} S={np.round(rec['S'], 4).tolist()} "
          f"xi={rec['xi']:.2f} n={np.round(rec['n'], 4).tolist()} arg1/pi={np.angle(lam[1]) / np.pi:.4f} t={rec['time_s']:.0f}s", flush=True)
    np.savez(npz, n=psi.n, **{f'AL{k}': psi.AL[k] for k in range(psi.n)}, **{f'AR{k}': psi.AR[k] for k in range(psi.n)}, **{f'C{k}': psi.C[k] for k in range(psi.n)})


V.run(Ws, 2, chis, d=2, tol=1e-9, maxit=800, seed=0, mode='damped', on_chi=on_chi, log=lambda r: None, tau0=0.5, tau_max=50.0, krylov=16)
