"""Analysis for the two-channel model M3: data_M3_<tag>.json ->
summary_M3_<tag>.json.  Two current modes at k = 2pi/J give v1, v2;
c = 6A/(pi vbar), vbar = (v1+v2)/2 (expect 2).  [numerical]
Claude Opus 5.5 subagent, 2026-12-11."""
import sys, json
import numpy as np
from cft_fit import casimir_c

G = {'g_k1': lambda d: d['Ek1'] - d['E0'], 'g_k1b': lambda d: d['Ek1b'] - d['E0'],
     'g_k2': lambda d: d['Ek2'] - d['E0'], 'g_charge': lambda d: d['Ep'] + d['Em'] - 2 * d['E0']}


def cft(ds):
    Js = sorted(int(j) for j in ds)
    E0 = np.array([ds[str(j)]['E0'] for j in Js])
    v1 = np.array([j * (ds[str(j)]['Ek1'] - ds[str(j)]['E0']) / (2 * np.pi) for j in Js])
    v2 = np.array([j * (ds[str(j)]['Ek1b'] - ds[str(j)]['E0']) / (2 * np.pi) for j in Js])
    vbar = 0.5 * (v1 + v2)
    # extrapolate vbar with last two sizes, v + a/J^2
    X = np.vstack([np.ones(2), 1 / np.array(Js[-2:], float) ** 2]).T
    vinf = float(np.linalg.solve(X, vbar[-2:])[0])
    c3, c2 = casimir_c(Js, E0, vinf)
    return dict(Js=Js, v1=v1.tolist(), v2=v2.tolist(), vbar_inf=vinf, c_triples=c3, c_pairs=c2)


def main(tag):
    D = json.load(open('data_M3_%s.json' % tag))
    S = dict(par=D['par'], cft_full=cft(D['full']), cft_eff={}, errors={})
    for n in ('1', '2', '3', '4'):
        ds = {J: D['eff'][J][n] for J in D['eff'] if n in D['eff'][J]}
        S['cft_eff'][n] = cft(ds)
        rows = []
        for J in sorted(D['full'], key=int):
            if J in D['eff'] and n in D['eff'][J]:
                f, e = D['full'][J], D['eff'][J][n]
                r = dict(J=int(J), dE0_per_cell=(e['E0'] - f['E0']) / int(J))
                for g, fn in G.items():
                    r['J_d' + g] = int(J) * (fn(e) - fn(f))
                rows.append(r)
        S['errors'][n] = rows
    json.dump(S, open('summary_M3_%s.json' % tag, 'w'), indent=1)
    for lab, c in [('full', S['cft_full'])] + [('eff' + n, S['cft_eff'][n]) for n in S['cft_eff']]:
        print(lab, 'v1', ['%.4f' % x for x in c['v1']], 'v2', ['%.4f' % x for x in c['v2']],
              'c', ['%d:%.4f' % (a, b) for a, b, _ in c['c_triples']], 'c_pairs', ['%d:%.4f' % (a, b) for a, b, _ in c['c_pairs']])
    for n, rows in S['errors'].items():
        print('order', n)
        for r in rows:
            print('  %3d %+.3e ' % (r['J'], r['dE0_per_cell']) + ' '.join('%+.3e' % r['J_d' + g] for g in G))


if __name__ == '__main__':
    main(sys.argv[1])
