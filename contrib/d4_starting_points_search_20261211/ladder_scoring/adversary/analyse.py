"""Fixed-density series of the label zero modes (from data/zm.jsonl). K_s = pi*sqrt(C_s/Delta_s) (bosonic
normalisation of ladder_fd: two free species -> K_s = 1, the SU(2) point)."""
import json, numpy as np
from fractions import Fraction
rows = {}
for l in open('data/zm.jsonl'):
    r = json.loads(l)
    if r.get('V', -2.2) != -2.2: continue
    p = list(r['twist_s'].keys())[0]; ph = float(p)
    Cs = 2 * (r['twist_s'][p] - r['E0'][0]) / ph ** 2
    rows[(r['L'], r['N'])] = (r['Delta_s'], Cs)
for rho in sorted({Fraction(N, L) for L, N in rows}, reverse=True):
    ser = sorted((L, N) for L, N in rows if Fraction(N, L) == rho)
    if len(ser) < 2: continue
    print('rho =', rho)
    print('   L  N   Delta_s   L*Delta_s    C_s      L*C_s    K_s    v_s=L*sqrt(D*C)/2')
    for L, N in ser:
        D, C = rows[(L, N)]
        print('%4d %2d  %.5f  %8.3f   %.5f  %7.4f  %5.3f  %5.3f' % (L, N, D, L * D, C, L * C, np.pi * np.sqrt(C / D), L * np.sqrt(D * C) / 2))
