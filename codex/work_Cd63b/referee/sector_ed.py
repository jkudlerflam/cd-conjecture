"""Referee: the sector estimate (2) directly by ED (no Bethe input).
H_N^0 = -J sum (SxSx+SySy+c SzSz), zero field, negative real hopping.
Reports max over n of L|F_2L(2n)-2F_L(n)| / (pi J s b(c)) for L = 2..Lmax.
Also checks the twist inequality (20) with a random hopping phase.
Usage: python3 sector_ed.py [Lmax]
"""
import sys
import numpy as np
from ed_core import sector_H, lowest

Lmax = int(sys.argv[1]) if len(sys.argv) > 1 else 8
rng = np.random.default_rng(7)
worst = 0; worst20 = 0
for c in (0.0, 0.1, 0.25, 1 / 3, 0.45, 0.6, 1 / np.sqrt(2)):
    s = np.sqrt(1 - c * c); b = 1.4 if c <= 1 / 3 else 1.5
    row = []
    for L in range(2, Lmax + 1):
        FL = [lowest(sector_H(L, n, -0.5, -c)) for n in range(0, L // 2 + 1)]
        F2 = [lowest(sector_H(2 * L, 2 * n, -0.5, -c)) for n in range(0, L // 2 + 1)]
        r = max(L * abs(F2[n] - 2 * FL[n]) for n in range(len(FL))) / (np.pi * s * b)
        row.append(r); worst = max(worst, r)
        # (20): 0 <= F^Phi - F <= J tan(pi/(2N)) at N = L, 2L
        for N in (L, 2 * L):
            phi = rng.uniform(-np.pi, np.pi) / N
            for m in range(0, N // 2 + 1):
                F0 = lowest(sector_H(N, m, -0.5, -c))
                Fp = lowest(sector_H(N, m, -0.5 * np.exp(1j * phi), -c))
                assert Fp >= F0 - 1e-10
                worst20 = max(worst20, (Fp - F0) / np.tan(np.pi / (2 * N)))
    print(f"c={c:.4f}: ratio by L = " + " ".join(f"{x:.4f}" for x in row), flush=True)
print(f"max ratio to (2) = {worst:.4f};  max (F^Phi-F)/tan(pi/2N) = {worst20:.4f} (must be <=1)")
