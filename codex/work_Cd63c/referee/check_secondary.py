"""Secondary claims of PROOF.md:
 S12: h = Jx XX + Jy YY + D(XY-YX) + (bz/2)(ZI+IZ), Jz=0:  Q_L^+ <= pi^2/4 + 2 pi  (pi^2/4 if D=0)
 S15: M formula for this bond
 S13 part 2: (47) |Jy|+|Jz|+|bz|+2|D| <= |Jx|/(6e)  =>  Q_L^+ <= 12
 S13 part 1: general bond, field B_h, two-spin column sum <= B_h/(4e)  =>  Q_L^+ <= 9/2
M is always computed by the convex gauge optimization. Includes a local optimizer for S12.
Usage: python3 check_secondary.py [LMAX]"""
import sys, numpy as np, edlib as e
from scipy.optimize import minimize
X, Y, Z, I2 = e.X, e.Y, e.Z, e.I2
LMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
rng = np.random.default_rng(5)
E1 = np.e

def bond44(Jx, Jy, Jz, D, bz):
    return (Jx*np.kron(X, X)+Jy*np.kron(Y, Y)+Jz*np.kron(Z, Z)+D*(np.kron(X, Y)-np.kron(Y, X))
            + bz/2*(np.kron(Z, I2)+np.kron(I2, Z)))

def Qmax(h, M, Ls):
    qs = [L*(e.ring_energy(h, 2*L)-2*e.ring_energy(h, L))/M for L in Ls]
    return max(qs), qs

# ---- S15 formula and S12 ----
worstM = 0; worst12 = -np.inf; worst12D0 = -np.inf; arg12 = None
for t in range(60):
    Jx, Jy, D, bz = rng.normal(size=4)
    if t % 3 == 0: D = 0.0
    if t % 5 == 0: bz = rng.choice([1, -1])*abs(Jx)  # near Ising-critical field
    if t % 7 == 0: Jy = Jx  # isotropic hopping
    h = bond44(Jx, Jy, 0, D, bz)
    M = e.M_gauge(h, starts=4, seed=t)
    ev = [np.sqrt(bz**2+(Jx-Jy)**2), -np.sqrt(bz**2+(Jx-Jy)**2), -np.sqrt((Jx+Jy)**2+4*D**2), np.sqrt((Jx+Jy)**2+4*D**2)]
    Mf = (max(ev)-min(ev))/2
    worstM = max(worstM, abs(M-Mf)/M)
    q, qs = Qmax(h, M, range(2, LMAX+1))
    if D == 0:
        worst12D0 = max(worst12D0, q)
    if q > worst12: worst12, arg12 = q, (Jx, Jy, D, bz)
print("S15: max rel |M_opt - M_formula| =", worstM)
print(f"S12 random: max Q = {worst12:.5f} (bound {np.pi**2/4+2*np.pi:.5f}) at (Jx,Jy,D,bz)={np.round(arg12,4)};"
      f" D=0 max Q = {worst12D0:.5f} (bound {np.pi**2/4:.5f})", flush=True)

# local optimizer on S12 (D=0 and D free), L=2..4
for Dfree in [False, True]:
    best = -np.inf
    for s in range(12):
        v0 = rng.normal(size=4)
        def f(v):
            Jx, Jy, D, bz = v
            if not Dfree: D = 0
            h = bond44(Jx, Jy, 0, D, bz)
            M = e.M_gauge(h, starts=1)
            return -max(L*(e.ring_energy(h, 2*L)-2*e.ring_energy(h, L))/M for L in (2, 3, 4))
        r = minimize(f, v0, method='Nelder-Mead', options=dict(maxiter=300, xatol=1e-5, fatol=1e-8))
        if -r.fun > best: best, bx = -r.fun, r.x
    print(f"S12 optimizer (D free={Dfree}), L<=4: max Q = {best:.5f} at {np.round(bx,4)}", flush=True)

# ---- S13 part 2 ----
w2 = -np.inf
for t in range(30):
    Jx = rng.choice([1, -1])
    raw = rng.random(4)*rng.choice([1, -1], 4)
    scale = 1/(6*E1)/np.sum(np.abs(raw)*np.array([1, 1, 1, 2]))*rng.uniform(0.5, 1.0)
    Jy, Jz, bz, D = raw*scale
    h = bond44(Jx, Jy, Jz, D, bz)
    M = e.M_gauge(h, starts=3, seed=t)
    q, _ = Qmax(h, M, range(2, LMAX+1))
    w2 = max(w2, q)
print(f"S13 part 2 regime: max Q = {w2:.6f} (bound 12)", flush=True)

# ---- S13 part 1: field along z of size B_h, random two-spin part with Pauli-coefficient sum <= B_h/(4e) ----
paul = [I2, X, Y, Z]
w1 = -np.inf
for t in range(20):
    Bh = 1.0
    c = rng.normal(size=(4, 4)); c[0, 0] = 0
    c *= (Bh/(4*E1))/np.abs(c).sum()*rng.uniform(0.5, 1.0)
    V = sum(c[a, b]*np.kron(paul[a], paul[b]) for a in range(4) for b in range(4))
    h = V+Bh/2*(np.kron(Z, I2)+np.kron(I2, Z))
    M = e.M_gauge(h, starts=3, seed=t)
    q, _ = Qmax(h, M, range(2, min(LMAX, 6)+1))
    w1 = max(w1, q)
print(f"S13 part 1 regime: max Q = {w1:.6f} (bound 4.5)", flush=True)
