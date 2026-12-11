"""Collect: two-size Casimir products (c*v)_eff at fixed density, k=1 level velocities, Luttinger (Delta*C) velocities.
Casimir: E0/L = e - pi (sum_i c_i v_i) / (6 L^2)  =>  S_cv = 6 A / pi from two sizes."""
import json, collections, os, numpy as np
def load(name):
    d = collections.defaultdict(dict)
    try:
        for l in open(os.environ.get('LFD_OUT', 'data') + '/spec_%s.jsonl' % name):
            r = json.loads(l); d[(r['L'], r['N'], r['cont'])][r['k']] = r['E']
    except FileNotFoundError: pass
    return d
def cas(e1, L1, e2, L2):
    A = (e2 / L2 - e1 / L1) / (1 / L1 ** 2 - 1 / L2 ** 2)
    return 6 * A / np.pi
def vk1(d, L, N, c):
    if 1 in d[(L, N, c)] and 0 in d[(L, N, c)]:
        return (d[(L, N, c)][1][0] - d[(L, N, c)][0][0]) * L / (2 * np.pi)
    return np.nan
for name in ['m3', 'm3_V-2.3', 'm3_V-1.8']:
    d = load(name)
    for rho, sz in [('1/6', [(24, 4), (36, 6)]), ('1/9', [(18, 2), (36, 4), (54, 6)])]:
        for kind in ['mixed', 'single']:
            cs = [('0%d%d' % (N // 2, N // 2)) if kind == 'mixed' else '00%d' % N for L, N in sz]
            have = [(L, N, c) for (L, N), c in zip(sz, cs) if 0 in d[(L, N, c)]]
            if len(have) < 2: continue
            out = []
            for a, b in zip(have, have[1:]):
                out.append('%s->%s: S_cv=%.3f' % (a[0], b[0], cas(d[a][0][0], a[0], d[b][0][0], b[0])))
            vs = ['v_k1(L=%d)=%.3f' % (h[0], vk1(d, *h)) for h in have]
            print(name, 'rho', rho, kind, '; '.join(out), '|', ' '.join(vs))
print()
for l in open(os.environ.get('LFD_OUT', 'data') + '/lutt_m3.jsonl') if True else []:
    r = json.loads(l)
    s = []
    for md in r['modes']:
        q = 2 if md['mode'] != 'charge' or r['cont'][0] == '0' and r['cont'][1] != '0' else 1
        if md['mode'] == 'charge': q = sum(1 for ch in r['cont'] if ch != '0')
        v = r['L'] * np.sqrt(max(md['Delta'] * md['C'], 0)) / q; K = np.pi * r['L'] * md['C'] / (v * q)
        s.append('%s: Delta=%.4f C=%.5f v=%.3f K=%.3f' % (md['mode'], md['Delta'], md['C'], v, K))
    print('lutt', r['point'], 'L=%d' % r['L'], r['cont'], ' | '.join(s))
