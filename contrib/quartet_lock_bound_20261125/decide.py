"""Can the quartet lock at the phase-1.53 bond?  The whole test, every input printed (output: decide_output.txt).

1. Threshold (THRESHOLD.md): it locks only if its locking length at zero mismatch, xi_det, is below
   2 x4 (1 + mixing) / q4 = 273 sites (worst case x4 = 1.29, q4 = 0.0104, mixing 10%).
2. Calibration (xyz_calib.py): open XXZ chain, Delta = 0.4285 (K = 0.780), plus the quartet analogue
   (g/2) sum_j [e^{-iq(j+1/2)} s+_j s+_{j+1} + h.c.] ~ cos(2 theta - q x).  S+ carries the pair's exponent and the
   anisotropy has x4 = 1/K = 1.282; the open ends leave theta free, as the qubit chain's number-conserving ends do.
   Locking length xi = 1/M with M = 0.0798 (g/0.2)^{1/(2 - x4)} (mass_gap.py).  The pair exponent eta is
   measured with the C193b estimator (codex/work_C193/ckpt_meas/ana193.py, frozen ranges); "drop" is
   eta(g = 0) - eta(g) at the same L.  Resonant: q = 0.  Detuned: q = the qubit chain's own finite-size mismatch,
   0.025, 0.022, 0.0186 at L = 64, 128, 256 (both sectors agree to 1e-4), and the same less 0.004.
3. Qubit chain (codex/work_C193/ckpt_meas/analysis.json, pair3): D(L) = eta(sym40_n316) - eta(p153_n316, rat_n316),
   sector by sector.  sym40_n316 is the symmetric-line bond with the same V/Delta = 40 and density 3/16.
   Model: D(L) = D0 - drop_res(L; xi_res) + drop_det(L; xi_det), with D0 free.  chi2 at 99% confidence.
"""
import json, sys, os, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'xyz_out')
C193 = os.path.join(HERE, '..', '..', 'codex', 'work_C193', 'ckpt_meas')
sys.path.insert(0, C193); import ana193 as A
FZ = [[0.10, 0.30], [0.15, 0.38]]
K = 0.780; X4 = 1 / K; B = 1 / (2 - X4); M02 = 0.0798
LS = (64, 128, 256)
QSETS = {'measured finite-size q(L)': {64: '0.025', 128: '0.022', 256: '0.0186'},       # C193b, both sectors to 1e-4
         'q(L) - 0.004': {64: '0.021', 128: '0.018', 256: '0.0146'}}                     # a +-0.002 error on Q, doubled by q = 2(Q - pi)
GS = ['0.032', '0.0219', '0.0195', '0.0118', '0.0072', '0.0044']
XI_LOCK = 2 * 1.29 * 1.10 / 0.0104
def xi(g): return 1 / (M02 * (float(g) / 0.2) ** B)
_c = {}
def eta(name, which):
    f = os.path.join(OUT, name)
    if f not in _c:
        d = json.load(open(f)); L = d['L']
        D = {(0, int(i0)): np.array([a + 1j * b for a, b in v]) for i0, v in d['Dt'].items()}
        _c[f] = A.EP(dict(L=L, D=D), 0, FZ)['eta']
    et = _c[f]
    return float(np.mean(et)) if which == 'mean' else float(et[int(which)])
def table(which, kind, qs=None):
    base = {L: eta(f'xc{L}_0.json', which) for L in LS}; t = {}
    for L in LS:
        pts = []
        for g in GS:
            name = f'xc{L}_{g}.json' if kind == 'res' else f'xd{L}_{g}_q{qs[L]}.json'
            if os.path.exists(os.path.join(OUT, name)): pts.append((xi(g), base[L] - eta(name, which)))
        t[L] = sorted(pts)
    return t
def interp(pts, x):
    """log-log interpolation of drop(xi); edge slopes outside the grid."""
    lx = np.log([p[0] for p in pts]); ly = np.log([max(p[1], 1e-7) for p in pts]); u = math.log(x)
    if u <= lx[0]: s = (ly[1] - ly[0]) / (lx[1] - lx[0]); return math.exp(ly[0] + s * (u - lx[0]))
    if u >= lx[-1]: s = (ly[-1] - ly[-2]) / (lx[-1] - lx[-2]); return math.exp(ly[-1] + s * (u - lx[-1]))
    return math.exp(float(np.interp(u, lx, ly)))
aj = json.load(open(os.path.join(C193, 'analysis.json')))['cand']
def qubit(which):
    def p3(b, L, P):
        p = aj[f'{b}_L{L}']['sec'][str(P)]['pair3']
        return p['eta_mean'] if which == 'mean' else p['eta'][int(which)]
    det = lambda L, P: (p3('p153_n316', L, P) + p3('rat_n316', L, P)) / 2
    ent = {L: np.array([p3(b, L, P) - det(L, P) for b in ('sym40_n316', 'sym80_n316') for P in (0, 1)]) for L in LS}
    D = {L: ent[L][:2].mean() for L in LS}                      # sym40 only, both sectors
    se = {L: ent[L].std(ddof=1) / math.sqrt(2) for L in LS}      # scatter of all four entries (incl. sym40 vs sym80)
    return D, se, ent
GRID = np.exp(np.linspace(math.log(150), math.log(20000), 400))
def run(which, lsub, xd_lo=XI_LOCK, verbose=False):
    Dq, se, ent = qubit(which)
    Dv = np.array([Dq[L] for L in lsub]); sv = np.array([se[L] for L in lsub]); ndof = len(lsub) - 1
    crit = {1: 6.63, 2: 9.21}[ndof]
    def chi2(model, infl):
        s = sv * infl; w = 1 / s ** 2; r = Dv - model; D0 = (w * r).sum() / w.sum()
        return float((((r - D0) / s) ** 2).sum())
    Rt = table(which, 'res'); out = {}
    print(f'\n=== estimator {which} (mean = frozen pair3, 0/1 = one fit range), sizes {lsub}')
    print('qubit D(L) = ' + ', '.join(f'{Dq[L]:+.4f}({se[L]:.4f})' for L in lsub) + f'   no locking: chi2 = {chi2(np.zeros(len(lsub)), 1):.2f} ({ndof} dof, 99% crit {crit})')
    if verbose:
        for L in LS: print(f'   L={L}: entries sym40 P0, P1, sym80 P0, P1 = ' + ' '.join(f'{x:+.4f}' for x in ent[L]))
    for qname, qs in QSETS.items():
        q = qname
        Dt = table(which, 'det', qs)
        if verbose:
            print(f'  analogue drops, detuned at {qname} = ' + ', '.join(qs[L] for L in LS) + ':')
            for L in LS:
                print(f'   L={L:3d} resonant ' + ' '.join(f'{x:.0f}:{d:.4f}' for x, d in Rt[L]) + '   detuned ' + ' '.join(f'{x:.0f}:{d:.4f}' for x, d in Dt[L]))
        if any(len(Dt[L]) < 2 for L in lsub): print(f'  [{qname}] not enough detuned points'); continue
        model = lambda xr, xd: np.array([-interp(Rt[L], xr) + interp(Dt[L], xd) for L in lsub])
        gmin = min(p[0] for p in Dt[256]); flag = f'  [detuned grid starts at {gmin:.0f}]' if gmin > XI_LOCK + 1 else ''
        line = f'  [{qname}] equal couplings, xi >= '
        for infl in (1.0, 1.5, 2.0):
            ok = [x for x in GRID if chi2(model(x, x), infl) <= crit]
            line += (f'{min(ok):.0f}' if ok else 'none') + f' (errors x{infl})  '; out[('eq', q, infl)] = min(ok) if ok else None
        print(line)
        xds = np.exp(np.linspace(math.log(xd_lo), math.log(XI_LOCK), 25)) if xd_lo < XI_LOCK else np.array([XI_LOCK])
        for infl in (1.0, 1.5, 2.0):
            pts = [(chi2(model(xr, xd), infl), xr, xd) for xd in xds for xr in GRID]
            allowed = [p for p in pts if p[0] <= crit]; best = min(pts)
            if not allowed:
                msg = f'excluded for any coupling ratio (min chi2 {best[0]:.1f} at xi_res = {best[1]:.0f}, xi_det = {best[2]:.0f})'
                out[('any', q, infl)] = None
            else:
                Rmin = min((xr / xd) ** (2 - X4) for _, xr, xd in allowed); xr_max = max(xr for _, xr, _ in allowed)
                msg = f'allowed only if g(1.53)/g(pi/2) >= {Rmin:.2f}, with the symmetric line locking too (xi_res <= {xr_max:.0f})'
                out[('any', q, infl)] = Rmin
            print(f'  [{qname}] locking at phase 1.53 (xi_det in [{xd_lo:.0f}, {XI_LOCK:.0f}]), errors x{infl}: {msg}{flag}')
    return out
if __name__ == '__main__':
    print(f'threshold: locking at phase 1.53 needs xi_det < 2 x 1.29 x 1.10 / 0.0104 = {XI_LOCK:.0f} sites')
    print('locking lengths of the calibration couplings: ' + ', '.join(f'g={g}: {xi(g):.0f}' for g in GS))
    run('mean', (64, 128, 256), verbose=True)
    for which in ('0', '1'): run(which, (64, 128, 256))
    for which in ('mean', '0', '1'): run(which, (128, 256))
    print('\n=== detuned calibration extrapolated to stronger coupling, xi_det down to 150 (edge slope)')
    for which in ('mean', '0', '1'): run(which, (64, 128, 256), xd_lo=150)
