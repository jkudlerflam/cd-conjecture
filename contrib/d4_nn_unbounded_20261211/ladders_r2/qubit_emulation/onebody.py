"""One-body and content checks of the zig-zag leading model (zz.eff_zigzag).

(1) N=1 spectrum on L rungs vs the analytic bands:
      period-2 (tauD=0):     e(p, +-) = 2 - 2 cos(4p) +- tauR - mu,  p = 2 pi n / L (leg momentum)
      one-site (tauD=tauR):  e(k) = 2 - 2 cos(8k) + 2 tau cos k - mu, k = 2 pi n / (2L) (chain momentum)
    (leg leading model H_leg = K4 + 2N: one particle hops by -1 over 4 leg sites = 8 chain sites).
(2) Residue content (n_0..n_3, x mod 4 summed over legs): ||[H, C]|| for the content projectors.
(3) Ground state at fixed N: weight on single-residue configurations (residue purity) for both variants.
Usage: python3 onebody.py L tau [N]
"""
import sys
import numpy as np
from zz import eff_zigzag, content, leg

L = int(sys.argv[1]); tau = float(sys.argv[2]); Nn = int(sys.argv[3]) if len(sys.argv) > 3 else 2
q, m = 1, 4
ls = leg(L, q)
for name, tD in (('period2', 0.0), ('onesite', tau)):
    B, H = eff_zigzag(L, q, tau, tD, N=1, legstates=ls)
    ev = np.sort(np.linalg.eigvalsh(H.toarray()))
    if tD == 0:
        p = 2 * np.pi * np.arange(L) / L
        an = np.sort(np.concatenate([2 - 2 * np.cos(4 * p) + s * tau for s in (1, -1)]))
    else:
        k = 2 * np.pi * np.arange(2 * L) / (2 * L)
        an = np.sort(2 - 2 * np.cos(8 * k) + 2 * tau * np.cos(k))
    print(f'{name}: N=1 max|ED - analytic| = {np.abs(ev - an).max():.2e}; '
          f'lowest 6: {np.round(ev[:6], 4)}')
    B, H = eff_zigzag(L, q, tau, tD, N=Nn, legstates=ls)
    cont = [content(a, b, L, m) for a, b in B]
    keys = sorted(set(cont))
    Hd = H.toarray()
    leak = 0.0
    for c in keys:
        sel = np.array([cc == c for cc in cont])
        leak = max(leak, np.abs(Hd[np.ix_(~sel, sel)]).max() if (~sel).any() else 0.0)
    w, V = np.linalg.eigh(Hd)
    g = V[:, 0] ** 2
    pure = sum(g[i] for i, c in enumerate(cont) if max(c) == Nn)
    print(f'   N={Nn}: dim {len(B)}, max content-changing matrix element {leak:.3f}, '
          f'E0 = {w[0]:.4f} (deg {np.sum(np.abs(w - w[0]) < 1e-9)}), single-residue weight of a ground vector {pure:.3f}')
