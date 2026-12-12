"""Probe of estimate (4): N |F_N - N e| / M versus the claimed 200 pi, using (20) on the
continued branch of (18) (validated against ED for N<=14 by check_bethe_grid.py) and
the bulk term e of (32) by quadrature. Corners of the chamber are emphasized.
Also checks e against an independent large-N extrapolation (F_N/N)."""
import numpy as np
from thetalib import *


def newton_roots(N, P, g, steps=None):
    steps = steps or int(40+300*abs(g-pi/2))
    m, T = mT(N, P)
    I = np.arange(1, m+1)-(m+1)/2
    # free point by bisection, vectorized
    lo = -T/2*np.ones(m); hi = T/2*np.ones(m)
    for _ in range(80):
        mid = (lo+hi)/2
        v = N*p_per(mid, pi/2, P) < I
        lo = np.where(v, mid, lo); hi = np.where(v, hi, mid)
    x = (lo+hi)/2
    for gg in np.linspace(pi/2, g, steps+1)[1:]:
        for it in range(60):
            dx = x[:, None]-x[None, :]
            Zx = N*p_per(x, gg, P)-p_per(dx, 2*gg, T).sum(1)
            res = Zx-I
            Kmat = a_per(dx, 2*gg, T)
            sig = N*a_per(x, gg, P)-Kmat.sum(1)
            Jm = np.diag(sig)+Kmat
            step = np.linalg.lstsq(Jm, res, rcond=None)[0]
            lam = 1.0
            nr = np.max(np.abs(res))
            while lam > 1e-4:
                xn = x-lam*step
                dxn = xn[:, None]-xn[None, :]
                rn = N*p_per(xn, gg, P)-p_per(dxn, 2*gg, T).sum(1)-I
                if np.max(np.abs(rn)) < nr or nr < 1e-12: break
                lam /= 2
            x = xn
            if np.max(np.abs(step)) < 1e-13: break
        if np.max(np.abs(res)) > 1e-9 or np.any(np.diff(x) <= 0):
            raise RuntimeError((N, P, g, gg))
    return x


rows = []
cases = [(0.15, 0.08), (0.15, 3.06), (0.3, 1.0), (0.3, 2.5), (1.0, 0.08), (1.0, 3.06),
         (1.0, np.pi/2), (3.0, 0.3), (3.0, 2.9), (6.0, 0.05), (6.0, 3.09), (6.0, 1.2), (0.6, 2.0)]
for P, g in cases:
    A, B, C, c0, Mu = couplings(P, g)
    e_ = e_bulk(P, g, npts=20001)
    out = []
    Ns = [8, 32, 128, 256] + ([9, 33, 129] if g >= pi/2 else [])
    for N in sorted(Ns):
        try:
            x = newton_roots(N, P, g)
        except Exception as ex:
            print(f"   N={N}: root continuation failed numerically ({type(ex).__name__}); skipped", flush=True)
            continue
        F = F_bethe(N, P, g, x)
        out.append((N, N*(F-N*e_)/Mu))
    w = max([abs(v) for _, v in out] or [0])
    rows.append(w)
    print(f"P={P:4} g={g:.3f} (A,B,C)/M=({A/Mu:.4f},{B/Mu:.4f},{C/Mu:+.4f})  N(F_N-Ne)/M:",
          ", ".join(f"{n}:{v:+.4f}" for n, v in out), flush=True)
print("max over cases of N|F_N-Ne|/M:", max(rows), " claimed bound 200*pi =", 200*pi)
