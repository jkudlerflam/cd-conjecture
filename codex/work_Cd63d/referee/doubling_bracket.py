"""Zero-mode part of the replacement-bound quantity L (E_2L - 2 E_L).

Under (20), L (E_2L - 2 E_L) = (pi/8) sum_j U_j + pi b W [D_V(2y)/2 - 2 D_V(y)],
y = M chi. Since Lambda is a lattice, 2 Lambda is inside Lambda and
D_V(2y) <= 4 D_V(y), so the bracket is <= 0 and vanishes on recurrent sizes.
This script scans the bracket for two branches with V = identity (units of
pi v), where the Casimir part is 1/4.
Run: python3 -B referee/doubling_bracket.py"""
import itertools
import numpy as np


def D(y):
    best = np.inf
    for coset in (0.0, 0.5):
        c = np.round(np.asarray(y) - coset)
        for d in itertools.product(range(-2, 3), repeat=len(y)):
            z = c + np.array(d) + coset
            s = int(round(z.sum()))
            if (coset == 0.0 and s % 2) or (coset == 0.5 and s % 2 == 0):
                continue
            best = min(best, float(((z - y) ** 2).sum()))
    return best


grid = np.linspace(0, 1, 121)
br = [D(2 * np.array([a, b])) / 2 - 2 * D(np.array([a, b])) for a in grid for b in grid]
diag = [D(2 * np.array([a, a])) / 2 - 2 * D(np.array([a, a])) for a in grid]
print("bracket over generic y: min %.4f max %.2e" % (min(br), max(br)))
print("bracket on the diagonal y=(x,x) (reflection-symmetric one band): min %.4f" % min(diag))
print("so L(E_2L - 2E_L)/(pi v) lies in [%.4f, 0.25] for two branches" % (0.25 + min(br)))
