"""Central-charge estimators used in this folder (own fits; calibrated on exact controls at the same sizes).

open_fits(S, m, q):  entropies S[x-1] at the cuts x = 1..m-1 of an open chain of m (logical) sites.
   Calabrese-Cardy S = (c/6) ln[(2 Le/pi) sin(pi x/Le)] + s0 with Le = m+1, after removing the period-q
   oscillation in three ways: (A) q-point moving average, (B) free constant-amplitude cos/sin(2 pi k x/q) terms,
   (C) (B) with amplitude decaying as chord^{-1/2}.  Central windows x in [f m, (1-f) m], f = 0.1, 0.2, 0.3.
   Returns all estimates; the reported value is the median and the error is half the full spread.
pair_estimate(S1, m1, S2, m2, q): c = 6 [Sbar(m2) - Sbar(m1)] / ln(chord2/chord1) using q-averaged central entropies.
idmrg_fit(runs): S versus ln xi (xi the largest correlation length over parity sectors), bond-averaged S,
   linear fits on the last 3, 4 and 5 bond dimensions; median and half-spread.
usage: python3 fit_c.py      (prints and writes fits.json from wall_out/ and fourterm_out/)
"""
import json, os, glob
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def chordX(x, Le):
    return np.log((2 * Le / np.pi) * np.sin(np.pi * x / Le)) / 6


def open_fits(S, m, q):
    S = np.asarray(S); x = np.arange(1, m); Le = m + 1.0
    X = chordX(x, Le)
    est = {}
    for f in (0.1, 0.2, 0.3):
        sel = (x >= f * m) & (x <= (1 - f) * m)
        # (A) moving average over q consecutive cuts
        if q > 1:
            k = np.convolve(S, np.ones(q) / q, mode='valid'); xk = np.convolve(x, np.ones(q) / q, mode='valid')
        else:
            k, xk = S, x
        sk = (xk >= f * m) & (xk <= (1 - f) * m)
        A = np.vstack([chordX(xk[sk], Le), np.ones(sk.sum())]).T
        est['A_f%.1f' % f] = float(np.linalg.lstsq(A, k[sk], rcond=None)[0][0])
        for name, amp in (('B', np.ones_like(X)), ('C', np.sin(np.pi * x / Le) ** -0.5 * (Le / np.pi) ** -0.5)):
            cols = [X, np.ones_like(X)]
            for kk in range(1, q // 2 + 1):
                cols.append(amp * np.cos(2 * np.pi * kk * x / q))
                if 2 * kk != q:
                    cols.append(amp * np.sin(2 * np.pi * kk * x / q))
            A = np.vstack(cols).T[sel]
            est['%s_f%.1f' % (name, f)] = float(np.linalg.lstsq(A, S[sel], rcond=None)[0][0]) * 1.0
    # coefficient of X is c (X already contains the 1/6)
    vals = np.array(list(est.values()))
    return dict(estimates=est, c=float(np.median(vals)), err=float((vals.max() - vals.min()) / 2))


def central_avg(S, m, q):
    x = np.arange(1, m); mid = m // 2
    sel = np.arange(mid - q // 2 - (0 if q % 2 else 1), mid - q // 2 - (0 if q % 2 else 1) + q)
    sel = sel[(sel >= 1) & (sel <= m - 1)]
    return float(np.mean(np.asarray(S)[sel - 1])), float(np.mean(chordX(sel, m + 1.0)))


def pair_estimate(S1, m1, S2, m2, q):
    a, xa = central_avg(S1, m1, q); b, xb = central_avg(S2, m2, q)
    return float((b - a) / (xb - xa))


def idmrg_fit(runs):
    pts = []
    for r in runs:
        xi = r.get('xi_max') or r.get('xi_parity_even')
        pts.append((r['chi'], np.log(xi), float(np.mean(r['S']))))
    pts.sort()
    out = {}
    for k in (3, 4, 5):
        if len(pts) >= k:
            lx = np.array([p[1] for p in pts[-k:]]); s = np.array([p[2] for p in pts[-k:]])
            out['last%d' % k] = float(6 * np.polyfit(lx, s, 1)[0])
    if len(pts) >= 2:
        out['last2'] = float(6 * (pts[-1][2] - pts[-2][2]) / (pts[-1][1] - pts[-2][1]))
    vals = np.array(list(out.values()))
    return dict(points=[dict(chi=p[0], ln_xi=p[1], S=p[2]) for p in pts], estimates=out,
                c=float(np.median(vals)) if len(vals) else None, err=float((vals.max() - vals.min()) / 2) if len(vals) else None)


if __name__ == '__main__':
    res = dict(wall=[], wall_pairs=[], idmrg=[])
    W = {}
    for f in sorted(glob.glob(os.path.join(HERE, 'wall_out', '*.json'))):
        d = json.load(open(f))
        if d.get('mode') == 'embed':
            S = d['S_aligned_after']; key = ('qubit-embed', d['q'], d['m'], d['lam'])
            extra = dict(E_logical_plus_walls=d['E_logical_plus_walls'], E_after_qubit_dmrg=d['E_after_qubit_dmrg'],
                         max_S_change_vs_embedded=float(np.abs(np.array(d['S_aligned_after']) - np.array(d['S_aligned_embedded'])).max()))
        elif d['mode'] == 'logical':
            S = d['S_aligned']; key = ('logical', d['q'], d['m'], 0.0); extra = dict(E=d['E'], chi=d['chi_max'])
        else:
            S = d['S_aligned']; key = ('qubit-direct', d['q'], d['m'], d['lam']); extra = dict(E=d['E'], chi=d['chi_max'])
        q, m = key[1], key[2]
        if m < 8:
            continue
        fit = open_fits(S, m, q)
        W[key] = S
        rec = dict(kind=key[0], q=q, m=m, lam=key[3], exact_c=q - 1, c=fit['c'], err=fit['err'], **extra)
        res['wall'].append(rec); print(json.dumps(rec))
    for (kind, q, m, lam), S in W.items():
        if kind == 'logical' and (kind, q, 2 * m, lam) in W:
            c2 = pair_estimate(S, m, W[(kind, q, 2 * m, lam)], 2 * m, q)
            rec = dict(kind='logical pair', q=q, m1=m, m2=2 * m, c=c2); res['wall_pairs'].append(rec); print(json.dumps(rec))
    for f in sorted(glob.glob(os.path.join(HERE, 'fourterm_out', 'idmrg_*.json'))):
        d = json.load(open(f))
        fit = idmrg_fit(d['runs'])
        rec = dict(file=os.path.basename(f), **fit); res['idmrg'].append(rec)
        print(os.path.basename(f), 'c =', fit['c'], '+-', fit['err'], fit['estimates'])
    # B(ii): open chains of the four-term chain; the original estimator (central-quarter means, slope across L)
    # and a per-L Calabrese-Cardy fit across cuts (period-2 and period-4 oscillations removed as in open_fits).
    F = {}
    for f in sorted(glob.glob(os.path.join(HERE, 'fourterm_out', 'finite_*.json'))):
        d = json.load(open(f))
        for r in d['runs']:
            F[(d['delta'], d['h'], d['L'], r['chi'])] = (np.array(r['S']), r['E'], d['parity'])
    res['finite'] = []
    for (dl, h, L, chi), (S, E, par) in sorted(F.items()):
        l = np.arange(1, L); sel = (l >= 3 * L / 8) & (l <= 5 * L / 8)
        Sbar = float(S[sel].mean()); Xbar = float(chordX(l[sel], L).mean())
        fit = open_fits(S, L, 4)   # cuts l=1..L-1 of L sites, Le = L+1
        rec = dict(delta=dl, h=h, L=L, chi=chi, parity=par, E=E, Sbar=Sbar, Xbar=Xbar, c_profile=fit['c'], c_profile_err=fit['err'])
        for L0 in sorted({k[2] for k in F if k[2] < L}):
            if (dl, h, L0, chi) in F:
                S0 = F[(dl, h, L0, chi)][0]; l0 = np.arange(1, L0); s0 = (l0 >= 3 * L0 / 8) & (l0 <= 5 * L0 / 8)
                rec['slope_from_L%d' % L0] = float((Sbar - S0[s0].mean()) / (Xbar - chordX(l0[s0], L0).mean()))
        res['finite'].append(rec); print(json.dumps(rec))
    json.dump(res, open(os.path.join(HERE, 'fits.json'), 'w'), indent=1)
