"""Steelman ingredient on the actual m=4 two-particle relative graph (Q=0).
Gap chains A: g=5,9,13,... (gap residue 1) and B: g=7,11,... (gap residue 3); relative hop amplitude -1
(= -2t at Q=0, t=1/2 units absorbed), contact potentials V(5)=v, V(7)=w (literal m=4 model, t=1: v=(10/3)/2 in units of the relative hop 2t, w=0),
label-exchange links (x,y)->(x+d,y-d): g=5<->11 and g=7<->9 with amplitude -J.
Transmission A->B at energy E=-2cos k. Scan v at fixed w=0 to find a transparent point."""
import json, os
import numpy as np
from scipy.optimize import brentq

def T(k, J, v, w, n=40):
    E = -2 * np.cos(k); S = -np.exp(1j * k)            # lead self-energy (hop -1): Sigma = g_surface
    N = 2 * n; H = np.zeros((N, N), complex)
    A = lambda i: i; B = lambda i: n + i
    for i in range(n - 1):
        H[A(i), A(i + 1)] = H[A(i + 1), A(i)] = -1; H[B(i), B(i + 1)] = H[B(i + 1), B(i)] = -1
    H[A(0), A(0)] = v; H[B(0), B(0)] = w
    H[A(0), B(1)] = H[B(1), A(0)] = -J; H[B(0), A(1)] = H[A(1), B(0)] = -J
    H[A(n - 1), A(n - 1)] += S; H[B(n - 1), B(n - 1)] += S
    G = np.linalg.inv(E * np.eye(N) - H); Gam = -2 * S.imag
    return float(Gam * Gam * abs(G[A(n - 1), B(n - 1)]) ** 2)

out = {}
for J in (0.2, 0.05):
    ks = 1e-4
    vs = np.linspace(-1.5, 3.0, 2251)
    Ts = np.array([T(ks, J, v, 0.0) for v in vs])
    i = int(np.argmax(Ts)); vbest = float(vs[i])
    # refine
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda v: -T(ks, J, v, 0.0), bounds=(vbest - 0.01, vbest + 0.01), method='bounded')
    vstar = float(r.x)
    out[f"J={J}"] = dict(v_star=vstar, T_at_vstar={f"k={k}": T(k, J, vstar, 0.0) for k in (1e-2, 1e-3, 1e-4)},
                         T_literal_v=T(ks, J, (10 / 3) / 2.0, 0.0), T_v0=T(ks, J, 0.0, 0.0))
    print(J, out[f"J={J}"])
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "steelman_resonance.json"), "w"), indent=1)

# two tunings (v and w): search for T(k->0)=1
from scipy.optimize import minimize
for J in (0.2, 0.05):
    best = None
    for v0 in np.linspace(-1.2, -0.6, 13):
        for w0 in np.linspace(-1.2, -0.6, 13):
            t = T(1e-4, J, v0, w0)
            if best is None or t > best[0]: best = (t, v0, w0)
    r = minimize(lambda p: -T(1e-4, J, p[0], p[1]), [best[1], best[2]], method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-12))
    v, w = r.x
    out[f"J={J}_two_tunings"] = dict(v=float(v), w=float(w), T={f"k={k}": T(k, J, v, w) for k in (1e-2, 1e-3, 1e-4)})
    print(J, "two tunings", out[f"J={J}_two_tunings"])
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "steelman_resonance.json"), "w"), indent=1)
