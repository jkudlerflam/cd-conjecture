"""Ground-content path along eps = D*u for u = lin and one-raised (pure Python, stored energies).
Lists every content change for D in [0, Dc] -- tests the 'drops from N/n to 0 in a single step' claim."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adv_thresholds import load, threshold
E_all = load()
def gs(E, eps):
    es = sorted(eps); best = None
    for p, e in E.items():
        v = e + sum(a * b for a, b in zip(p, es))
        if best is None or v < best[0] - 1e-12: best = (v, p)
    return best[1]
for (n, N), E in sorted(E_all.items()):
    if n == 2: continue
    for name, u in (('lin', [a / (n - 1) for a in range(n)]), ('one', [0.0] * (n - 1) + [1.0])):
        d, _ = threshold(E, u)
        path = []; steps = 4000
        for i in range(steps + 1):
            D = (d * 1.02 if d else 0.5) * i / steps
            p = gs(E, [D * x for x in u])
            if not path or path[-1][1] != p: path.append((round(D * n * n, 3), p))
        if len(path) > 2 or (N % n == 0 and N >= 2 * n and len(path) != 2):
            print(f'n={n} N={N} {name}: n2*Dc={d * n * n if d is not None else None:.2f} path={path}')
