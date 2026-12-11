"""Does the m=3 mixing window survive the range-3 restriction? (zig-zag, period 2)

In zig-zag order (A_x=2x, B_x=2x+1) the mixing terms of ../mixing have qubit ranges
  tau, W (rung 2x,2x+1): range 2;  Vm n_{B_x} n_{A_{x+1}} (2x+1,2x+2): range 2;
  Vp n_{A_x} n_{B_{x+1}} (2x,2x+3): range 4;  X (plaquette pair exchange on 2x..2x+3): range 4.
A range-3 period-2 qubit chain keeps tau, W, Vm and must drop Vp = X = 0. Scan that restricted class with the mixing
team's leading model (../mixing/effmodel_contacts.py, units of t, energies + N tau as in their sectors.py).
Usage: python3 range3_mixing_scan.py L N [coarse|fine]
"""
import sys, itertools
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'mixing'))
from effmodel_contacts import legdata, build, lowest, cyclic_reps
L = int(sys.argv[1]); N = int(sys.argv[2]); q = 3; t = 128 / 3
legs = legdata(L, q, N)
conts = list(cyclic_reps(N, 3))
import numpy as np
GRID = {'coarse': ([0.3, 1, 3], [0, 10], [0, -1, -2, -3, -4, -5, -6, -7, -8, -10, -12]),
        'fine': ([0.1, 0.3, 0.6, 1], [10], list(np.round(np.arange(-1.0, -4.01, -0.25), 2)))}[sys.argv[3] if len(sys.argv) > 3 else 'coarse']
for tau, W, V in itertools.product(*GRID):
    p = dict(tau=tau * t, W=W * t, Vp=0.0, Vm=V * t, X=0.0)
    e = {c: lowest(build(L, q, c, p, legs)[1])[0] / t + N * tau for c in conts}
    s = sorted(e.items(), key=lambda kv: kv[1])
    like = [v for c, v in e.items() if max(c) == N][0]
    flag = 'MIXED-UNBOUND' if max(s[0][0]) != N and s[0][1] > 0 else ('mixed-bound' if max(s[0][0]) != N else '')
    print(tau, W, V, ' '.join(f'{"".join(map(str, c))}:{v:+.3f}' for c, v in s), flag, flush=True)
