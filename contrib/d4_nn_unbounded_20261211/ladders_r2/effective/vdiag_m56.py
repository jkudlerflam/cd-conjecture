"""Order-r^8 unlike-pair potentials V_diag(g) of the exact period-m qubit parent (m=5,6), from the literal Schur
hierarchy of contrib/qubit_resonance_hierarchy_20261116 (model.hierarchy), open interval of L sites.
V2(x,g) - V1(x) - V1(x+g): pair potential with single-particle boundary terms removed.
usage: python3 vdiag_m56.py m L"""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / 'contrib' / 'qubit_resonance_hierarchy_20261116'))
import model as MD
from algebra import occupations
m, L = int(sys.argv[1]), int(sys.argv[2])
P, K, stages = MD.hierarchy(L, MD.qvalue(m), periodic=False)
M = K[2].toarray(); pos = {int(s): i for i, s in enumerate(P)}; ns = occupations(L)[P]
t = MD_t = (2048 / (3 * (123 + 55 * np.sqrt(5)))) if m == 5 else 832 / 2187
adj = np.zeros_like(M)
for col, state in enumerate(P):
    for j in range(L - m):
        k = j + m
        if ns[col, j] != ns[col, k]:
            dest = state ^ (1 << j) ^ (1 << k)
            if dest in pos: adj[pos[dest], col] += 1
degree = adj.sum(axis=0).real
pot = (M + t * adj - np.diag(t * degree)).diagonal().real
V1 = {}
for i, s in enumerate(P):
    occ = np.flatnonzero(ns[i])
    if len(occ) == 1: V1[int(occ[0])] = pot[i]
out = {}
for i, s in enumerate(P):
    occ = np.flatnonzero(ns[i])
    if len(occ) == 2:
        x, y = occ; g = int(y - x)
        out.setdefault(g, []).append(pot[i] - V1[x] - V1[y])
res = {g: (float(np.mean(v)), float(np.std(v)), len(v)) for g, v in sorted(out.items())}
print('m', m, 'L', L, 't', t, 'V1 range', min(V1.values()), max(V1.values()))
for g, (mu, sd, n) in res.items():
    print('gap %2d  residue diff %d  V/t = %.6f  (spread %.1e over %d positions)' % (g, g % m, mu / t, sd / t, n))
json.dump(dict(m=m, L=L, t=t, V=res), open('data/vdiag_m%d_L%d.json' % (m, L), 'w'))
