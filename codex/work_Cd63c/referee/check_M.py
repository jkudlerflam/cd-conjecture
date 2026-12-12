"""Finding 1: compare the gauge-optimized half spread (convex optimization) with A+B."""
import numpy as np, edlib as e
rng = np.random.default_rng(1)
worst = 0
for t in range(300):
    J = rng.normal(size=3)*rng.choice([1, 1e-3, 10])
    if t % 5 == 0: J[rng.integers(3)] = 0
    if t % 7 == 0: J[1] = J[0]*rng.choice([1, -1])
    h = e.xyz_bond(J)
    M = e.M_gauge(h, starts=4, seed=t)
    a = np.sort(np.abs(J))[::-1]
    worst = max(worst, abs(M-(a[0]+a[1]))/max(a[0]+a[1], 1e-300))
print("300 XYZ bonds: max relative |M_opt - (A+B)| =", worst)
