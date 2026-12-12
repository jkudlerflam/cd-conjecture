"""Local optimizer maximizing Q_L = L(E_2L - 2E_L)/M over XYZ triples (unit sphere),
for each L=2..LMAX, from many random starts (all sign patterns). M from the convex
gauge optimization (checked equal to A+B by check_M.py; A+B used here for speed).
Usage: python3 optimize_Q.py [LMAX]"""
import sys, numpy as np, edlib as e
from scipy.optimize import minimize
LMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
rng = np.random.default_rng(11)

def Qof(v, L):
    J = v/np.linalg.norm(v)
    a = np.sort(np.abs(J))[::-1]
    M = a[0]+a[1]
    return L*(e.ring_energy(e.xyz_bond(J), 2*L)-2*e.ring_energy(e.xyz_bond(J), L))/M

overall = (-np.inf, None, None)
for L in range(2, LMAX+1):
    best = (-np.inf, None)
    nst = 24 if L <= 4 else 10
    for s in range(nst):
        v0 = rng.normal(size=3)
        if s < 8:  # one start in each sign octant, and near Heisenberg-like points
            v0 = np.array([(-1)**(s >> k & 1) for k in range(3)])*(1+0.3*rng.random(3))
        r = minimize(lambda v: -Qof(v, L), v0, method='Nelder-Mead',
                     options=dict(xatol=1e-6, fatol=1e-9, maxiter=400))
        if -r.fun > best[0]:
            best = (-r.fun, r.x/np.linalg.norm(r.x))
    J = best[1]
    print(f"L={L}: max Q_L found = {best[0]:.6f} at J = {np.round(J, 5)}  (sorted |J| = {np.round(np.sort(np.abs(J))[::-1], 5)})", flush=True)
    if best[0] > overall[0]: overall = (best[0], L, J)
print("overall max:", overall, " claimed bounds 500pi =", 500*np.pi, ", 550pi =", 550*np.pi)
