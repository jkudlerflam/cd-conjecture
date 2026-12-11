"""Open-chain free entanglement for members whose scales are resolvable in double precision
(coef_n2: v_F/|T00| ~ 1.8e-4, u = 1e-6). c from chord fit over cuts in [0.2N, 0.8N] (smoothing +-2 cells),
and size doubling of the smoothed mid-chain entropy."""
import json, sys
import numpy as np
from dmrg import coef2_terms, free_open
from estimator_test import est

out = []
for N in [int(a) for a in sys.argv[1].split(",")]:
    n, one, two = coef2_terms(N, 0.0)
    Nf, C, E = free_open(n*N, one)
    xs = np.arange(1, N)
    S = []
    for x in xs:
        w = np.linalg.eigvalsh(C[:n*x, :n*x]); w = w[(w > 1e-14) & (w < 1-1e-14)]
        S.append(float(-np.sum(w*np.log(w)+(1-w)*np.log(1-w))))
    r = dict(N=N, filling=Nf, gap=float(min(abs(E))), c_chord=est(S, N, 0), c_chord_smooth=est(S, N, 2), S=S)
    print(N, Nf, round(r["c_chord"], 3), round(r["c_chord_smooth"], 3), flush=True)
    out.append(r)
json.dump(out, open("data/free_open_coef_n2.json", "w"))
