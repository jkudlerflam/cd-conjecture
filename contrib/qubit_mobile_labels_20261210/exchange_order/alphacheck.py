"""Claim tested: modulo one-body terms (u N, t T1, f source, scalar), the order-6 effective operator on P4
depends on ALL admissible nearest-neighbour jets (orders 1..7) only through one complex number g,
  K6(J) - K6(0) = onebody + (|g|^2/t) D_m + sum_j [ g (n_(j-m) - n_(j+m)) b^dag_j + h.c. ]
(the alpha structure of resonant_liquids DERIVATION eq. 4).  Joint least-squares fit; residual reported."""
import sys, json
import numpy as np
from scipy import sparse
from jets import admissible, ct_ops
from micro import staged, default_jets

q = int(sys.argv[1]); L = int(sys.argv[2]); m = 4 if q == 1 else 3
t = 1.0 if q == 1 else 128/3
d0 = staged(L, default_jets(q), 6); P4 = d0['P4']; K0 = d0['F'][2]
pos = {int(s): i for i, s in enumerate(P4)}
n4 = len(P4)
Dm = np.zeros((n4, n4)); Cc = np.zeros((n4, n4))
for i, s in enumerate(P4):
    s = int(s)
    Dm[i, i] = sum(1 for j in range(L) if s >> j & 1 and s >> ((j+m) % L) & 1)
    for j in range(L):
        if not s >> j & 1:
            amp = (s >> ((j-m) % L) & 1) - (s >> ((j+m) % L) & 1)
            y = s | (1 << j)
            if amp and y in pos:
                Cc[pos[y], i] += amp       # g * (...) b^dag_j  : column s -> row y
ops = [op[P4][:, P4].toarray() for op in ct_ops(L)]
basis = ops + [Dm.astype(complex), (Cc + Cc.T).astype(complex), (1j*Cc - 1j*Cc.T)]
Amat = np.array([b.ravel() for b in basis]).T
Ar = np.vstack([Amat.real, Amat.imag])
rng = np.random.default_rng(11)
rows = []
for trial in range(8):
    ex = {1: {'v': 0.1*rng.normal()}, 2: {k: 0.1*(rng.normal()+(1j*rng.normal() if k != 'v' else 0)) for k in 'vab'}}
    for k in (3, 4, 5, 6, 7):
        ex[k] = {key: 0.1*(rng.normal()+(1j*rng.normal() if key != 'v' else 0)) for key in 'vpab'}
    J, rep = admissible(L, q, ex)
    if not rep.get('ok'):
        rows.append(dict(trial=trial, ok=False)); print(trial, 'not admissible'); continue
    K = staged(L, J, 6)['F'][2]; D = (K - K0).ravel()
    c, *_ = np.linalg.lstsq(Ar, np.concatenate([D.real, D.imag]), rcond=None)
    res = float(np.abs(Amat @ c - D).max())
    g = c[-2] + 1j*c[-1]; x = c[-3]
    rows.append(dict(trial=trial, ok=True, residual=res, Dm_coeff=x, g=[g.real, g.imag], g2_over_t=abs(g)**2/t,
                     max_change=float(np.abs(D).max())))
    print(trial, f'residual {res:.2e}  Dm coeff {x:.6g}  |g|^2/t {abs(g)**2/t:.6g}  |g| {abs(g):.4g}  max|dK6| {np.abs(D).max():.3g}', flush=True)
json.dump(rows, open(f'alphacheck_q{q}_L{L}.json', 'w'), indent=1)
