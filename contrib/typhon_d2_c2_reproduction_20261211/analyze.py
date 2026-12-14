"""Read-out for the independent reproduction (Claude Opus 5.5 subagent, 2026-12-11).

usage: python3 analyze.py <results dir or run json> [...]      (pure Python, standard library only)

Prints, for every run, the chi ladder (energy, discarded weight, Sbar_W, entropy step, variance per site,
density) and, per model, (i) lowest-energy state per (L, sector) with the spread over initial states and the
repository's recorded energies, (ii) c_two between sizes for W = 1, 6, 12 and the central quarter, on each
sector and on the ground branch, (iii) c from the Calabrese-Cardy profile, (iv) power-law vs exponential fits of
the correlators of the final states.
"""
import glob
import json
import os
import math
import sys


class _np:
    """the few numpy operations this read-out needs, in pure Python (lists of floats)"""
    inf = math.inf

    @staticmethod
    def log(x):
        return [math.log(v) for v in x] if isinstance(x, (list, tuple)) else math.log(x)

    @staticmethod
    def array(x):
        return list(x)


np = _np

# repository values: (model, L, P) -> (E_phys, chi, source)
REF = {
    ('p153c', 64, 0): (-650.0414853399, 384, 'C190g outG'), ('p153c', 64, 1): (-650.0414362973, 384, 'C190g outG'),
    ('p153c', 128, 0): (-1290.1134157022, 512, 'C190g outG'), ('p153c', 128, 1): (-1290.1134107388, 512, 'C190g outG'),
    ('p153c', 256, 0): (-16.4289407788 - 256 * 9.97589125, 1024, 'C190g outX1024'),
    ('p153c', 256, 1): (-16.4289592620 - 256 * 9.97589125, 1536, 'C190x1536'),
    ('p153c', 512, 0): (-22.888109303030003 - 512 * 9.97589125, 2048, 'C195 x2048'),
    ('sym40_n316', 128, 0): (-1290.1231026155, 512, 'C190g outG'),
    ('sym40_n316', 128, 1): (-1290.1231205671, 512, 'C190g outG'),
    ('sym40_n316', 256, 0): (-16.4089046252 - 256 * 9.976047250613814, 1024, 'C190g outX1024'),
    ('sym40_n316', 256, 1): (-16.4089111057 - 256 * 9.976047250613814, 1536, 'C190x1536'),
    ('sym40_n316', 512, 1): (-22.848509106552196 - 512 * 9.976047250613814, 2048, 'C195 x2048'),
    ('fourterm', 32, 0): (-1.0600995322 * 32, 384, 'TeNPy table'), ('fourterm', 64, 0): (-1.0490937648 * 64, 384, 'TeNPy'),
    ('fourterm', 128, 0): (-133.564501760, 1024, 'TeNPy / C190 indep'), ('fourterm', 256, 0): (-266.417714562, 1024, 'TeNPy'),
}
# repository entropy readings, Sbar6 (C190 convention), for orientation
REF_S6 = {('p153c', 128, 0): 1.8591, ('p153c', 128, 1): 1.8510, ('p153c', 256, 0): 2.0907, ('p153c', 256, 1): 2.0938,
          ('p153c', 512, 0): 2.3195, ('sym40_n316', 128, 0): 1.8183, ('sym40_n316', 128, 1): 1.8310,
          ('sym40_n316', 256, 0): 2.0641, ('sym40_n316', 256, 1): 2.0650, ('sym40_n316', 512, 1): 2.2940}


def load(paths):
    recs = []
    for p in paths:
        fs = sorted(glob.glob(os.path.join(p, '*.json'))) if os.path.isdir(p) else [p]
        for f in fs:
            try:
                d = json.load(open(f))
            except Exception:
                continue
            if isinstance(d, dict) and 'run' in d and 'stages' in d:
                d['_file'] = f
                recs.append(d)
    return recs


def mname(rec):
    return rec['run']['model']['name']


def fit_line(x, y):
    """least squares y = a x + b; returns ((a, b), rms residual)"""
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxx = sum((u - mx) ** 2 for u in x)
    a = sum((u - mx) * (v - my) for u, v in zip(x, y)) / sxx
    b = my - a * mx
    rms = math.sqrt(sum((v - a * u - b) ** 2 for u, v in zip(x, y)) / n)
    return (a, b), rms


def envelope(r, g, w=6):
    """block maxima of |g| over consecutive blocks of w separations"""
    r, g = [float(v) for v in r], [abs(v) for v in g]
    xs, ys = [], []
    for k in range(0, len(r) - w + 1, w):
        blk = g[k:k + w]
        j = k + max(range(len(blk)), key=lambda i: blk[i])
        if g[j] > 0:
            xs.append(r[j]); ys.append(g[j])
    return xs, ys


def decay_fits(r, g, rmin, rmax):
    x, y = envelope(r, g)
    keep = [i for i in range(len(x)) if rmin <= x[i] <= rmax]
    x, y = [x[i] for i in keep], [y[i] for i in keep]
    if len(x) < 4:
        return None
    (pw, _), rms_p = fit_line(np.log(x), np.log(y))
    (ex, _), rms_e = fit_line(x, np.log(y))
    return dict(power_exp=-pw, power_rms=rms_p, xi=(-1 / ex if ex < 0 else np.inf), exp_rms=rms_e,
                better='power' if rms_p < rms_e else 'exp', n=len(x), gmin=float(min(y)))


def main(paths):
    recs = load(paths)
    print('runs read: %d' % len(recs))
    by = {}
    for rec in recs:
        run = rec['run']
        by.setdefault((mname(rec), run['L'], run['P']), []).append(rec)
    # ---------------------------------------------------------------- per run
    for key in sorted(by):
        for rec in by[key]:
            run = rec['run']
            print('\n== %s  model=%s L=%d P=%d init=%s status=%s wall=%.1fh' % (
                run['tag'], mname(rec), run['L'], run['P'], run['init'], rec['status'], rec.get('t_wall', 0) / 3600))
            prev = None
            for st in rec['stages']:
                dS = st['Sbar6'] - prev if prev is not None else float('nan')
                prev = st['Sbar6']
                print('  chi=%5d sweeps=%d E=%.10f Echk=%.10f trunc=%.1e last_dE=%s S1=%.5f S6=%.5f S12=%.5f SQ=%.5f dS6=%+.4f '
                      'cprof=%.3f/%.3f var/L=%s n_mid=%.4f N=%.3f' % (
                          st['chi'], st['sweeps'], st['E_phys'], st['E_check_phys'], st['trunc'],
                          ('%.1e' % st['last_dE']) if st.get('last_dE') is not None else '-',
                          st['Sbar1'], st['Sbar6'], st['Sbar12'], st['SbarQ'], dS, st['c_prof_half'],
                          st['c_prof_half_smooth'], ('%.2e' % st['variance_per_site']) if 'variance_per_site' in st else '-',
                          st['n_mid'], st['N_tot']))
            if rec['status'] != 'done' and rec['hist']:
                h = rec['hist'][-1]
                print('  [running] last sweep chi=%d sweep=%d E=%.10f trunc=%.1e S6(sweep)=%.5f t=%.0fs nmv=%d' % (
                    h['chi'], h['sweep'], h['E_phys'], h['trunc'], h['Sbar6'], h['t'], h['nmv']))
    # ---------------------------------------------------------------- ground states and seeds
    print('\n######## lowest energy per (model, L, sector); spread over initial states at the same chi')
    best = {}
    for key in sorted(by):
        rows = [(rec['stages'][-1]['E_phys'], rec['stages'][-1]['chi'], rec) for rec in by[key] if rec['stages']]
        if not rows:
            continue
        rows.sort(key=lambda t: t[0])
        best[key] = rows[0][2]
        # spread at the largest chi common to all
        common = set.intersection(*[set(st['chi'] for st in rec['stages']) for _, _, rec in rows])
        spread = ''
        if len(rows) > 1 and common:
            c = max(common)
            Es = [[st['E_phys'] for st in rec['stages'] if st['chi'] == c][0] for _, _, rec in rows]
            Ss = [[st['Sbar6'] for st in rec['stages'] if st['chi'] == c][0] for _, _, rec in rows]
            spread = ' | %d inits at chi=%d: dE=%.1e dS6=%.1e' % (len(rows), c, max(Es) - min(Es), max(Ss) - min(Ss))
        ref = REF.get(key)
        rs = ''
        if ref:
            rs = ' | repo %.10f (chi %d, %s): ours - repo = %+.2e' % (ref[0], ref[1], ref[2], rows[0][0] - ref[0])
        if key in REF_S6:
            rs += ' | repo S6 %.4f vs ours %.4f' % (REF_S6[key], rows[0][2]['stages'][-1]['Sbar6'])
        print('%-12s L=%3d P=%d  E=%.10f chi=%d (%s)%s%s' % (key[0], key[1], key[2], rows[0][0], rows[0][1],
                                                           rows[0][2]['run']['tag'], spread, rs))
    # ---------------------------------------------------------------- c_two
    print('\n######## c_two = 6 [Sbar(L2) - Sbar(L1)] / ln(L2/L1), highest chi at each size')
    models = sorted(set(k[0] for k in best))
    for m in models:
        Ls = sorted(set(k[1] for k in best if k[0] == m))
        for P in (0, 1, 'g'):
            for L1, L2 in zip(Ls[:-1], Ls[1:]):
                def pick(L):
                    if P == 'g':
                        cands = [best[k] for k in best if k[0] == m and k[1] == L]
                        if not cands:
                            return None
                        return min(cands, key=lambda r: r['stages'][-1]['E_phys'])
                    return best.get((m, L, P))
                a, b = pick(L1), pick(L2)
                if a is None or b is None:
                    continue
                sa, sb = a['stages'][-1], b['stages'][-1]
                out = []
                for W in ('Sbar1', 'Sbar6', 'Sbar12', 'SbarQ'):
                    out.append('%s %.3f' % (W, 6 * (sb[W] - sa[W]) / np.log(L2 / L1)))
                # matched chi
                cm = set(s['chi'] for s in a['stages']) & set(s['chi'] for s in b['stages'])
                mt = ''
                if cm:
                    c = max(cm)
                    s1 = [s for s in a['stages'] if s['chi'] == c][0]
                    s2 = [s for s in b['stages'] if s['chi'] == c][0]
                    mt = ' | matched chi %d: S6 %.3f' % (c, 6 * (s2['Sbar6'] - s1['Sbar6']) / np.log(L2 / L1))
                print('%-12s sector %s  %d(P%d, chi %d) -> %d(P%d, chi %d):  %s%s' % (
                    m, P, L1, a['run']['P'], sa['chi'], L2, b['run']['P'], sb['chi'], '  '.join(out), mt))
    # ---------------------------------------------------------------- c_two(128 -> 256) chi by chi
    print('\n######## c_two(L1 -> L2) at W = 6, L1 at its largest chi, L2 at each finished stage '
          '(and, marked *, the last finished sweep of a stage still running)')
    for m in models:
        Ls = sorted(set(k[1] for k in by if k[0] == m))
        for L1, L2 in zip(Ls[:-1], Ls[1:]):
            for P in (0, 1, 'g'):
                def ground(L):
                    ks = [k for k in best if k[0] == m and k[1] == L]
                    return min(ks, key=lambda k: best[k]['stages'][-1]['E_phys'])[2] if ks else None
                P1_, P2_ = (ground(L1), ground(L2)) if P == 'g' else (P, P)
                if (m, L1, P1_) not in by or (m, L2, P2_) not in by:
                    continue
                a = best.get((m, L1, P1_))
                sa = a['stages'][-1]
                row = []
                for rec in sorted(by[(m, L2, P2_)], key=lambda r: r['run']['tag']):
                    pts = [(st['chi'], st['Sbar6'], '') for st in rec['stages']]
                    if rec['status'] != 'done' and rec['hist']:
                        h = rec['hist'][-1]
                        if not rec['stages'] or h['chi'] > rec['stages'][-1]['chi']:
                            pts.append((h['chi'], h['Sbar6'], '*s%d' % h['sweep']))
                    row.append('%s: ' % rec['run']['tag'] + ' '.join(
                        '%d%s %.3f' % (c, t, 6 * (s - sa['Sbar6']) / math.log(L2 / L1)) for c, s, t in pts if c >= 256))
                print('%-11s %s  L1=%d P%d chi %d S6 %.5f -> L2=%d P%d | %s' % (
                    m, P, L1, P1_, sa['chi'], sa['Sbar6'], L2, P2_, ' || '.join(row)))
    # ---------------------------------------------------------------- correlators
    print('\n######## correlator envelopes, reference i0 = L/4, r in [8, L/2]: power-law exponent vs correlation length')
    for key in sorted(best):
        st = best[key]['stages'][-1]
        if 'corr' not in st:
            continue
        L = key[1]
        c = st['corr']
        for ref in (L // 4, L // 8):
            d = c.get('ref%d' % ref)
            if d is None:
                continue
            i0, js = d['i0'], list(d['j'])
            print('%s L=%d P=%d chi=%d (%s) i0=%d' % (key[0], L, key[2], st['chi'], best[key]['run']['tag'], i0))
            for name in ('G1', 'nn_conn', 'anom2', 'pair2', 'pair3', 'quart2', 'quart3'):
                if name == 'nn_conn':
                    g = list(d['nn_conn'])
                else:
                    g = [complex(a, b) for a, b in zip(d[name + '_re'], d[name + '_im'])]
                rr = [j - i0 for j in js]
                f = decay_fits(rr, g, 8, L // 2)
                if f:
                    print('   %-8s power-law exponent %.3f (rms %.3f) | exp xi %.1f (rms %.3f) -> %s;  |g| at largest r %.2e' % (
                        name, f['power_exp'], f['power_rms'], f['xi'], f['exp_rms'], f['better'], f['gmin']))
                    sel = [abs(v) for rv, v in zip(rr, g) if L // 8 <= rv <= L // 2]
                    print('            mean |g| over r in [L/8, L/2]: %.3e' % (sum(sel) / len(sel)))
        for sep in (1, 2, 3):
            v = [abs(complex(a, b)) for a, b in zip(c['P1pt_sep%d_re' % sep], c['P1pt_sep%d_im' % sep])]
            n = len(v)
            dist = [min(x, n - 1 - x) + 1 for x in range(n)]
            f = decay_fits(dist[: n // 2], v[: n // 2], 8, L // 2)
            mid = sum(v[L // 2 - 8: L // 2 + 8]) / len(v[L // 2 - 8: L // 2 + 8])
            if f:
                print('   <b_i b_i+%d> vs edge distance: power %.3f (rms %.3f) | exp xi %.1f (rms %.3f) -> %s; mean at centre %.2e' % (
                    sep, f['power_exp'], f['power_rms'], f['xi'], f['exp_rms'], f['better'], mid))

if __name__ == '__main__':
    main(sys.argv[1:])
