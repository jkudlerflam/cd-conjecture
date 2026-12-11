"""List every N=3 off-diagonal eps^6 element of (all - base) by move shape (translation-normalised).
usage: python ana3.py L [name]"""
import sys, numpy as np
L = int(sys.argv[1]); name = sys.argv[2] if len(sys.argv) > 2 else 'all'
z = np.load(f'k8_L{L}_eps6.npz'); w = z['words']
D = z[f'{name}_6'] - z['base_6']
occ = [tuple(j for j in range(L) if (int(s) >> j) & 1) for s in w]
shapes = {}
for j in range(len(w)):
    if len(occ[j]) != 3: continue
    for i in np.flatnonzero(np.abs(D[:, j]) > 1e-9):
        if i == j or len(occ[i]) != 3: continue
        a, b = set(occ[j]), set(occ[i])
        out_, in_, spec = sorted(a - b), sorted(b - a), sorted(a & b)
        allp = out_ + in_ + spec
        # normalise: shift so that the minimal circular arc containing all starts at 0
        best = None
        for s0 in allp:
            f = lambda xs: tuple(sorted((x - s0) % L for x in xs))
            key = (f(out_), f(in_), f(spec))
            sp = max(max(k) if k else 0 for k in key)
            if best is None or sp < best[0]: best = (sp, key)
        res = lambda xs: sorted(x % 4 for x in xs)
        lab = 'Na_cons' if res(a) == res(b) else 'Na_CHANGE'
        shapes.setdefault((lab,) + best[1], set()).add(round(float(D[i, j]), 6))
for k, v in sorted(shapes.items(), key=lambda kv: (kv[0][0], -max(abs(x) for x in kv[1]))):
    print(k[0], 'out', k[1], 'in', k[2], 'spect', k[3], sorted(v))
