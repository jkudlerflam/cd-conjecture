"""Free-Dirac deficit table at W = 1, 6, 12 and the locking length at which the deficit equals a given bound."""
import numpy as np
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ff_calib import S_cuts
k = 6 / np.log(2)
xis = [512, 768, 1024, 1536, 2048, 3072, 4096]
for W in (1, 6, 12):
    b256, b512 = S_cuts(256, 0.0, W), S_cuts(512, 0.0, W)
    c0 = k * (b512 - b256)
    defs = []
    for xi in xis:
        m = 2.0 / xi
        defs.append(c0 - k * (S_cuts(512, m, W) - S_cuts(256, m, W)))
    print(f"W={W:2d} massless {c0:.4f}  deficit: " + "  ".join(f"xi={x}:{d:.4f}" for x, d in zip(xis, defs)))
    for bound in (0.05, 0.07, 0.10):
        lx, ld = np.log(xis), np.log(defs)
        xi_min = float(np.exp(np.interp(-np.log(bound), -ld, lx)))
        print(f"      deficit <= {bound:.2f}  ->  xi >= {xi_min:7.0f}")
