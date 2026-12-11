"""Analysis of data_<CONFIG>.json -> summary_<CONFIG>.json and a text table.
[numerical]  Provenance: toy_numerics workstream, Claude Opus 5.5, 2026-12-11.
"""
import sys, json
import numpy as np
from cft_fit import velocity, casimir_c

GAPS = {'g_k1': lambda d: d['Ek1'] - d['E0'],
        'g_k2': lambda d: d['Ek2'] - d['E0'],
        'g_k0b': lambda d: d['E0b'] - d['E0'],
        'g_charge': lambda d: d['Ep'] + d['Em'] - 2 * d['E0']}


def cft(dset):
    Js = sorted(int(j) for j in dset)
    E0 = [dset[str(j)]['E0'] if str(j) in dset else dset[j]['E0'] for j in Js]
    Ek1 = [dset[str(j)]['Ek1'] for j in Js]
    vJ, v = velocity(Js, E0, Ek1)
    c3, c2 = casimir_c(Js, E0, v)
    gc = [dset[str(j)]['Ep'] + dset[str(j)]['Em'] - 2 * dset[str(j)]['E0'] for j in Js]
    # charge-gap to current-gap ratio  = 2 * x_charge (x_charge = 1/(4K)-type exponent; K-dependent, universal)
    ratio = [gc[i] / (Ek1[i] - E0[i]) for i in range(len(Js))]
    r2 = [(dset[str(j)]['Ek2'] - dset[str(j)]['E0']) / (dset[str(j)]['Ek1'] - dset[str(j)]['E0']) for j in Js]
    gs_k0 = all(dset[str(j)]['E0'] <= dset[str(j)]['E0_kpi'] + 1e-12 for j in Js)
    return dict(Js=Js, vJ=vJ.tolist(), v=v, c_triples=c3, c_pairs=c2,
                charge_over_current=ratio, k2_over_k1=r2, gs_at_k0=gs_k0)


def main(name):
    D = json.load(open('data_%s.json' % name))
    full, eff = D['full'], D['eff']
    S = dict(config=name, par=D['par'], term_norms=D.get('eff_term_norm_per_order'),
             locality_check_order4=D.get('locality_check_order4'))
    S['cft_full'] = cft(full) if len(full) >= 3 else None
    orders = sorted({int(n) for J in eff for n in eff[J]})
    S['cft_eff'] = {}
    for n in orders:
        dd = {J: eff[J][str(n)] for J in eff if str(n) in eff[J]}
        if len(dd) >= 3:
            S['cft_eff'][n] = cft(dd)
    # errors eff - full
    err = {}
    for n in orders:
        rows = []
        for J in sorted(full, key=int):
            if J not in eff or str(n) not in eff[J]:
                continue
            f, e = full[J], eff[J][str(n)]
            row = dict(J=int(J), dE0=e['E0'] - f['E0'], dE0_per_cell=(e['E0'] - f['E0']) / int(J))
            for g, fn in GAPS.items():
                row['d' + g] = fn(e) - fn(f)
                row['J_d' + g] = int(J) * (fn(e) - fn(f))
            rows.append(row)
        err[n] = rows
    S['errors'] = err
    # locality test: fit J*dg = a + b/J^2 + c*J on J >= 8.  A local residual
    # gives c = 0 (gap error ~ 1/J); an extensive/non-local gap error would
    # show up as c != 0 (dg ~ const) -- reported as c*Jmax/a.
    fits = {}
    for n in orders:
        rows = [r for r in err[n] if r['J'] >= 8]
        if len(rows) < 4:
            continue
        Jv = np.array([r['J'] for r in rows], float)
        fits[n] = {}
        for g in GAPS:
            y = np.array([r['J_d' + g] for r in rows])
            X = np.vstack([np.ones_like(Jv), 1 / Jv ** 2, Jv]).T
            (a, b, c), *_ = np.linalg.lstsq(X, y, rcond=None)
            fits[n][g] = dict(a=float(a), b=float(b), c=float(c), c_Jmax_over_a=float(c * Jv[-1] / a))
    S['locality_fits'] = fits
    # local-vs-local proxy: J*(g_eff_n - g_eff_nmax) on all eff sizes (both
    # are sums of local terms); compare with J*(g_eff_n - g_full) where both exist
    nmax = orders[-1] if orders else 0
    proxy = {}
    for n in orders[:-1]:
        rows = []
        for J in sorted(eff, key=int):
            if str(nmax) not in eff[J] or str(n) not in eff[J]:
                continue
            row = dict(J=int(J))
            for g, fn in GAPS.items():
                row['J_d' + g] = int(J) * (fn(eff[J][str(n)]) - fn(eff[J][str(nmax)]))
            rows.append(row)
        proxy[n] = rows
    S['local_proxy_vs_order%d' % nmax] = proxy
    json.dump(S, open('summary_%s.json' % name, 'w'), indent=1)
    # text
    print('config', name, D['par'])
    print('term norms per order', S['term_norms'])
    for n in orders:
        print('order', n, ': J, dE0/J, J*dg_k1, J*dg_k2, J*dg_k0b, J*dg_charge')
        for r in err[n]:
            print('  %3d %+.3e %+.3e %+.3e %+.3e %+.3e' % (r['J'], r['dE0_per_cell'], r['J_dg_k1'], r['J_dg_k2'],
                                                         r['J_dg_k0b'], r['J_dg_charge']))
    for n in proxy:
        print('proxy J*(g_eff%d - g_eff%d) k1,k2,k0b,charge:' % (n, nmax))
        for r in proxy[n]:
            print('  %3d %+.3e %+.3e %+.3e %+.3e' % (r['J'], r['J_dg_k1'], r['J_dg_k2'], r['J_dg_k0b'], r['J_dg_charge']))
    for n in fits:
        print('fit order', n, {g: '%.2e / %.2e (%.2f)' % (v['a'], v['c'], v['c_Jmax_over_a']) for g, v in fits[n].items()})
    for lab, c in [('full', S['cft_full'])] + [('eff%d' % n, S['cft_eff'][n]) for n in S['cft_eff']]:
        if c is None:
            continue
        print(lab, 'v=%.5f' % c['v'], 'c_triples', ['%d:%.4f' % (a, b) for a, b, _ in c['c_triples']],
              'gs@k0', c['gs_at_k0'])
        print('     charge/current', ['%.4f' % x for x in c['charge_over_current']])


if __name__ == '__main__':
    main(sys.argv[1])
