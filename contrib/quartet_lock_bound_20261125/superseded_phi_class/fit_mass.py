"""Soliton mass M (inverse sites) from |<S^- S^+>(r)| ~ A K_0(M r) in the bulk window, for each staggered field h."""
import os, json, glob, numpy as np
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "xxz_out")
from scipy.special import k0
from scipy.optimize import curve_fit
rows = []
for f in sorted(glob.glob(os.path.join(OUT, 'm[0-9]*_*.json'))):
    d = json.load(open(f)); g = np.abs(np.array([a for a, b in d['corr']])); r = np.arange(1, len(g) + 1)
    L, h = d['L'], d['h']
    # window: from r = 8 until the signal falls to 1e-10 or r = L/2 - 8 (stay away from the far edge)
    sel = (r >= 8) & (r <= L // 2 - 8) & (g > 1e-11)
    fit = lambda r, lnA, M: lnA + np.log(k0(M * r))
    p, cov = curve_fit(fit, r[sel], np.log(g[sel]), p0=[0.0, 0.05])
    # local slope check at the end of the window
    rr = r[sel]; half = rr > rr[len(rr) // 2]
    p2, _ = curve_fit(fit, rr[half], np.log(g[sel][half]), p0=p)
    rows.append((h, L, p[1], p2[1], d['chi'], d['Sbar6_hist'][-1] - d['Sbar6_hist'][-3]))
    print(f'h={h:<6} L={L} chi={d["chi"]}  M={p[1]:.5f} (outer half {p2[1]:.5f})  xi=1/M={1/p[1]:8.1f}  dSbar6(last)={rows[-1][-1]:.1e}')
rows.sort()
h = np.array([x[0] for x in rows]); M = np.array([x[2] for x in rows])
small = h <= 0.1                      # lattice corrections are visible at h = 0.2 and 0.4
b, a = np.polyfit(np.log(h[small]), np.log(M[small]), 1)
for i in range(len(h) - 1):
    print(f'   local exponent h {h[i]} -> {h[i+1]}: {np.log(M[i+1] / M[i]) / np.log(h[i+1] / h[i]):.4f}')
K = 3.141592653589793 / (2 * (3.141592653589793 - np.arccos(-0.338)))
print(f'fit M = {np.exp(a):.4f} h^{b:.4f};  field theory exponent 1/(2-K) = {1/(2-K):.4f} (K = {K:.4f})')
i0 = int(np.argmin(h))
h0, M0 = float(h[i0]), float(M[i0])
json.dump(dict(A=float(np.exp(a)), b=float(b), K=K, h0=h0, M0=M0, b_ft=1 / (2 - K), rows=rows), open(os.path.join(OUT, 'mass_fit.json'), 'w'))
print(f'anchor h0={h0} M0={M0:.5f}; extrapolations below h0 use exponent {b:.4f} (fit, h<=0.1) and {1/(2-K):.4f} (field theory)')
