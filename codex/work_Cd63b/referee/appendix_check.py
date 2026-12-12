"""Referee: appendix estimates (A5) and (A6) by Bethe numerics.
e(nu) is obtained by Richardson extrapolation (error O(N^-2) then O(N^-4)) of
F_{2^k N}(2^k m)/(2^k N) up to 2^k N ~ 2048, then
  (A5) |F_N(m) - N e| <= 3 pi J s /(2 N (1-q)),   (A6) |F_N(m) - N e| <= 2 pi J s b/(3N)
are compared for small N."""
import numpy as np
from bethe_ref import Model, F_bethe, ell_b

worstA5 = 0; worstA6 = 0
for c in (0.0, 0.2, 0.4, 0.6, 1 / np.sqrt(2)):
    mod = Model(c); l, b = ell_b(c)
    for (N, m) in ((2, 1), (3, 1), (4, 1), (4, 2), (5, 2), (6, 1), (6, 3), (8, 3), (10, 5), (12, 5)):
        seq = []; Ns = []
        k = 0
        while N * 2**k <= 2048:
            seq.append(F_bethe(mod, N * 2**k, m * 2**k) / (N * 2**k)); Ns.append(N * 2**k); k += 1
        seq = np.array(seq)
        r1 = (4 * seq[1:] - seq[:-1]) / 3
        r2 = (16 * r1[1:] - r1[:-1]) / 15
        e = r2[-1]
        err = abs(seq[0] * N - N * e)
        worstA5 = max(worstA5, err / (3 * np.pi * mod.s / (2 * N * (1 - mod.q))))
        worstA6 = max(worstA6, err / (2 * np.pi * mod.s * b / (3 * N)))
print(f"max |F_N(m)-N e(nu)| / (A5 bound) = {worstA5:.4f};  / (A6 bound) = {worstA6:.4f}  (must be <= 1)")
