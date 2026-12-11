"""Central-charge estimators from data/runs.jsonl (largest chi per (m, L, x, sG, content, init)).

c_mid(L1,L2)   = 6 [S_L2(L2/2) - S_L1(L1/2)] / ln(L2/L1)                     (plain midpoint)
c_res(L1,L2)   = 6 [S_L2(l2) - S_L1(l1)] / [lnC(L2,l2) - lnC(L1,l1)],  l = multiple of m nearest L/2,
                 lnC(L,l) = ln[(2L/pi) sin(pi l/L)]                          (one residue class, chord length)
c_prof(L)      = slope*6 of S(l) vs lnC(L,l) for l = 0 mod m, l in [L/4, 3L/4]  (single-L profile fit)
Also: chi-sensitivity dS = S_mid(chi_max) - S_mid(chi_prev).
"""
import json, os, sys
import numpy as np
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))


def load(path=os.path.join(HERE, 'data', 'runs.jsonl')):
    runs = defaultdict(list)
    for line in open(path):
        r = json.loads(line)
        runs[(r['m'], r['L'], r['x'], r['sG'], tuple(r['content']), r['init'])].append(r)
    best = {}
    for k, rs in runs.items():
        rs.sort(key=lambda r: r['chi'])
        b = dict(rs[-1])
        b['dS_chi'] = rs[-1]['S'][k[1] // 2 - 1] - rs[-2]['S'][k[1] // 2 - 1] if len(rs) > 1 else float('nan')
        b['chi_prev'] = rs[-2]['chi'] if len(rs) > 1 else None
        best[k] = b
    return best


def lnC(L, l):
    return np.log(2 * L / np.pi * np.sin(np.pi * l / L))


def lstar(L, m):
    return int(m * round(L / 2 / m))


def c_mid(r1, r2):
    L1, L2 = r1['L'], r2['L']
    return 6 * (r2['S'][L2 // 2 - 1] - r1['S'][L1 // 2 - 1]) / np.log(L2 / L1)


def c_res(r1, r2, m):
    L1, L2 = r1['L'], r2['L']; l1, l2 = lstar(L1, m), lstar(L2, m)
    return 6 * (r2['S'][l2 - 1] - r1['S'][l1 - 1]) / (lnC(L2, l2) - lnC(L1, l1))


def c_prof(r, m):
    L = r['L']; S = np.array(r['S'])
    ls = np.array([l for l in range(m, L, m) if L / 4 <= l <= 3 * L / 4])
    if len(ls) < 2:
        return float('nan')
    return 6 * np.polyfit(lnC(L, ls), S[ls - 1], 1)[0]


def table(best, m, sG=1, init='rr', Ls=None, xs=None):
    rows = {}
    for (mm, L, x, s, cont, ini), r in best.items():
        if mm != m or s != sG or ini != init:
            continue
        bal = [L // m + (1 if a < L % m else 0) for a in range(m)]
        if list(cont) != bal:
            continue
        rows.setdefault(x, {})[L] = r
    return rows


if __name__ == '__main__':
    best = load()
    for m in sorted({k[0] for k in best}):
        rows = table(best, m)
        Ls = sorted({L for d in rows.values() for L in d if L % m == 0})
        print(f'\n=== m = {m}  (sG=+1, balanced, L = {Ls}) ===')
        mp = [(a, b) for i, a in enumerate(Ls) for b in Ls[i + 1:] if (a // 2) % m == (b // 2) % m]
        hdr = 'x      ' + ' '.join(f'cmid{a},{b}'.rjust(11) for a, b in mp) + \
              ' ' + ' '.join(f'cres{a},{b}'.rjust(11) for a, b in zip(Ls, Ls[1:])) + \
              ' ' + ' '.join(f'prof{L}'.rjust(8) for L in Ls) + '   maxtrunc  max|dS_chi|  E/L(Lmax)'
        print(hdr)
        for x in sorted(rows):
            d = rows[x]
            cm = [c_mid(d[a], d[b]) if a in d and b in d else np.nan for a, b in mp]
            cr = [c_res(d[a], d[b], m) if a in d and b in d else np.nan for a, b in zip(Ls, Ls[1:])]
            cp = [c_prof(d[L], m) if L in d else np.nan for L in Ls]
            tr = max(d[L]['trunc'] for L in d if L in Ls)
            ds = max(abs(d[L]['dS_chi']) for L in d if L in Ls)
            Lm = max(L for L in d if L in Ls)
            print(f'{x:5.2f}  ' + ' '.join(f'{c:11.3f}' for c in cm) + ' ' + ' '.join(f'{c:11.3f}' for c in cr) +
                  ' ' + ' '.join(f'{c:8.3f}' for c in cp) + f'   {tr:.1e}   {ds:.3f}   {d[Lm]["E"] / Lm:.6f}')
        if 1.0 in rows:
            d1 = rows[1.0]
            print('ratios c_res(x)/c_res(1) for successive L pairs:')
            for x in sorted(rows):
                d = rows[x]
                rr = [c_res(d[a], d[b], m) / c_res(d1[a], d1[b], m) if all(k in d and k in d1 for k in (a, b)) else np.nan
                      for a, b in zip(Ls, Ls[1:])]
                print(f'{x:5.2f}  ' + ' '.join(f'{v:7.3f}' for v in rr))
