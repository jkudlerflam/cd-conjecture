"""Analysis: Calabrese-Cardy OBC fits S(l) = c/6 ln[(2L/pi) sin(pi l/L)] + b, on block cuts (l = m*(i+1)),
raw and smoothed (moving average over w blocks), window l in [L/6, 5L/6]; composition energies and gaps.
Writes summary.json."""
import json, glob, os
import numpy as np
MM = {1: 4, 3: 3}

def ccfit(S, L, step, lo=1/6, hi=5/6, w=1):
    S = np.asarray(S, float)
    if w > 1: S = np.convolve(S, np.ones(w) / w, mode='same')
    l = step * (np.arange(len(S)) + 1)
    sel = (l >= lo * L) & (l <= hi * L)
    if w > 1: sel &= (np.arange(len(S)) >= w) & (np.arange(len(S)) < len(S) - w)
    X = np.log(2 * L / np.pi * np.sin(np.pi * l[sel] / L)) / 6
    A = np.vstack([X, np.ones_like(X)]).T
    c, b = np.linalg.lstsq(A, S[sel], rcond=None)[0]
    return float(c)

summ = dict(runs={}, calib={})
for f in sorted(glob.glob('runs/q*.json')):
    d = json.load(open(f)); q, L = d['q'], d['L']; m = MM[q]
    key = os.path.basename(f)[:-5]
    rows = []
    for r in d['res']:
        dens = np.array(r['dens']); pop = dens.sum(1)
        rows.append(dict(chi=r['chi'], E=r['E'], trunc=r['trunc'], Smid=r['S'][len(r['S']) // 2],
                         c_raw=ccfit(r['S'], L, m), c_w2=ccfit(r['S'], L, m, w=2), c_w4=ccfit(r['S'], L, m, w=4),
                         pop=np.round(pop, 3).tolist()))
    summ['runs'][key] = dict(q=q, L=L, comp=d['comp'], J=d['J'], sec=d['sec'], rows=rows)
for f in sorted(glob.glob('runs/calib_*.json')):
    d = json.load(open(f)); k, L = d['k'], d['L']
    ex = np.array(d['exact']); step = k
    Sb = ex[step - 1::step]   # cuts at multiples of k sites
    rows = [dict(chi='exact', c_raw=ccfit(Sb, L, step), c_w2=ccfit(Sb, L, step, w=2), c_w4=ccfit(Sb, L, step, w=4),
                 Smid=float(ex[L // 2 - 1]))]
    for r in d['res']:
        Sb = np.array(r['S'])[step - 1::step]
        rows.append(dict(chi=r['chi'], E=r['E'], c_raw=ccfit(Sb, L, step), c_w2=ccfit(Sb, L, step, w=2),
                         c_w4=ccfit(Sb, L, step, w=4), Smid=float(r['S'][L // 2 - 1])))
    summ['calib'][os.path.basename(f)[:-5]] = rows
json.dump(summ, open('summary.json', 'w'), indent=1)
for k, v in summ['runs'].items():
    for r in v['rows']:
        print(k, r['chi'], 'E %.5f' % r['E'], 'Smid %.3f' % r['Smid'], 'c raw/w2/w4 %.2f %.2f %.2f' % (r['c_raw'], r['c_w2'], r['c_w4']), r['pop'])
for k, v in summ['calib'].items():
    for r in v:
        print(k, r['chi'], 'Smid %.3f' % r['Smid'], 'c raw/w2/w4 %.2f %.2f %.2f' % (r['c_raw'], r['c_w2'], r['c_w4']))
