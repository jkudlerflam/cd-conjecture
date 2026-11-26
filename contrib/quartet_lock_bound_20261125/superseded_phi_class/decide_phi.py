"""Locking test for the quartet at the phase-1.53 bond.
Threshold (sine-Gordon commensurate-incommensurate transition): a cosine of dimension x whose operator carries
momentum q locks only if q < q_c = 2 x M, with M the soliton mass (inverse sites) of the same cosine at q = 0.
So locking needs xi_lock = 1/M < 2 x / q.  xi_lock is bounded below from the symmetric line (q = 0) by the
absence of an entropy deficit at L = 256 -> 512, calibrated on free fermions (x = 1) and on XXZ with a staggered
field (x = 1.281, the measured x4).  Inputs are listed with their sources; the worst case of each is used."""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "xxz_out"); sys.path.insert(0, HERE)
k = 6 / np.log(2)
# ---- inputs (sources in README) -------------------------------------------------------------------
x4_hi = 1.29            # 2 eta_pair: qubit chain 0.634-0.643 (C193b), effective model 0.62 (C192)
mix = 1.10              # allowance for charge-pseudospin mixing off the line (M_ab ~ -0.02 vs 0.32)
q4 = {'effective model L=256 (C192)': 2 * 0.0072, 'effective model L=128 (C192)': 2 * 0.0075,
      'qubit chain L=256, pair d=3 (C193b)': 2 * (np.pi - 3.1322355), 'qubit chain 1/L extrapolation': 2 * 0.0076,
      'qubit chain L=512 (finite-window carriers)': 0.0166}
q4_lo = 2 * (0.0072 - 0.002)   # effective model minus its stated momentum systematic
c_sym = {1: 1.971, 6: 1.983, 12: 1.993}     # sym40_n316, c_two(256@1536 -> 512@2048), REPORT 9.203 (lower bounds)
c_ref_hi = 2.05                             # generous upper end for an unlocked two-mode reading at 256 -> 512
# ---- threshold --------------------------------------------------------------------------------------
for name, q in q4.items():
    print(f'q4 = {q:.4f}  ({name})  ->  lock needs xi_lock < {2 * x4_hi * mix / q:6.0f} sites')
xi_need = 2 * x4_hi * mix / q4_lo
print(f'worst case q4 = {q4_lo:.4f}: lock needs xi_lock < {xi_need:.0f} sites')
dmax = {W: c_ref_hi - c for W, c in c_sym.items()}
print('deficit bound on the symmetric line:', {W: round(d, 3) for W, d in dmax.items()})
# ---- calibrations -----------------------------------------------------------------------------------
def xi_at(defs, xis, bound):
    lx, ld = np.log(xis), np.log(defs)
    o = np.argsort(-ld)
    return float(np.exp(np.interp(-np.log(bound), -ld[o], lx[o])))
out = {}
try:
    from ff_calib import S_cuts
    xis = np.array([512, 768, 1024, 1536, 2048, 3072, 4096])
    for W in (1, 6, 12):
        c0 = k * (S_cuts(512, 0, W) - S_cuts(256, 0, W))
        d = np.array([c0 - k * (S_cuts(512, 2 / x, W) - S_cuts(256, 2 / x, W)) for x in xis])
        out[('free fermion', W)] = xi_at(d, xis, dmax[W])
except Exception as e:
    print('free fermion calibration failed', e)
mf = json.load(open(os.path.join(OUT, 'mass_fit.json'))) if glob.glob(os.path.join(OUT, 'mass_fit.json')) else None
runs = {}
for f in glob.glob(os.path.join(OUT, 'c256_*.json')) + glob.glob(os.path.join(OUT, 'c512_*.json')):
    d = json.load(open(f))
    if d['chi'] == 160: runs[(d['L'], d['h'])] = d
if mf and (256, 0.0) in runs and (512, 0.0) in runs:
    hs = sorted(h for (L, h) in runs if L == 512 and h > 0 and (256, h) in runs)
    for W in (1, 6, 12):
        sb = lambda d: float(np.mean(np.array(d['S'])[(np.arange(1, d['L']) >= d['L'] // 2 - W) & (np.arange(1, d['L']) <= d['L'] // 2 + W)]))
        c0 = k * (sb(runs[(512, 0.0)]) - sb(runs[(256, 0.0)]))
        for bname, bb in (('fit', mf['b']), ('ft', mf['b_ft'])):
            rows = []
            for h in hs:
                M = mf['M0'] * (h / mf['h0']) ** bb        # anchored at the smallest measured field
                rows.append((1 / M, c0 - k * (sb(runs[(512, h)]) - sb(runs[(256, h)]))))
                if W == 6: print(f'XXZ ({bname} exponent {bb:.3f}) h={h}: xi=1/M={1/M:7.0f}  c_two massless {c0:.4f}  deficit {rows[-1][1]:.4f}')
            if len(rows) >= 2:
                xs, ds = np.array([r[0] for r in rows]), np.array([max(r[1], 1e-6) for r in rows])
                out[(f'XXZ x=1.281 ({bname})', W)] = xi_at(ds, xs, dmax[W])
for key, xi in out.items():
    print(f'{key[0]:22s} W={key[1]:2d}: deficit <= {dmax[key[1]]:.3f}  ->  xi_lock >= {xi:6.0f}   margin {xi / xi_need:5.1f}'
          f'   coupling may grow by x{(xi / xi_need) ** (2 - x4_hi):.2f} between pi/2 and 1.53 before locking')
