"""Collect the direct-jet runs: eps^6 exchange element, eps^7 elements out of N=2 (L-stable ones), eps^8 two-body changes
split into linear and quadratic in J (L=16, J=1 vs 0.5), one-body changes at every order."""
import json, glob
import numpy as np
out = {}
for q, m in ((3, 3), (1, 4)):
    runs = {}
    for f in sorted(glob.glob(f'direct_q{q}_L*_J1.0.json')):
        d = json.load(open(f)); runs[d['L']] = d
    res = dict(L=sorted(runs))
    res['order6_minus_PWP'] = {L: d['order6_change_minus_PWP'] for L, d in runs.items()}
    res['onebody_change'] = {L: {o: d[f'order{o}_change']['onebody'] for o in (6, 7, 8)} for L, d in runs.items()}
    ex6 = {}
    for L, d in runs.items():
        ex6[L] = {k: v['mean'] for k, v in d['order6_change']['two_body'].items() if v['kind'] != 'diagonal'}
    res['order6_two_body_nondiag'] = ex6
    # eps^7 from N=2: keep keys whose value agrees across all L >= 15
    big = [L for L in runs if L >= 15]
    keys = set.intersection(*[set(runs[L]['order7_from_N2']) for L in big])
    stable = {}
    for k in sorted(keys):
        vals = [runs[L]['order7_from_N2'][k][:2] for L in big]
        if max(abs(np.array(v) - np.array(vals[0])).max() for v in vals) < 1e-8:
            stable[k] = vals[0]
    res['order7_from_N2_L_stable'] = stable
    res['order7_n_elements'] = {L: len(runs[L]['order7_from_N2']) for L in runs}
    # eps^8 linear vs quadratic (L=16)
    d1 = json.load(open(f'direct_q{q}_L16_J1.0.json')); d5 = json.load(open(f'direct_q{q}_L16_J0.5.json'))
    lin, quad = {}, {}
    for k, v in d1['order8_change']['two_body'].items():
        a1 = complex(*v['mean']); a5 = complex(*d5['order8_change']['two_body'].get(k, {'mean': [0, 0]})['mean'])
        c2 = (a1 - 2 * a5) / 0.5; c1 = a1 - c2          # a(J) = c1 J + c2 J^2
        if abs(c1) > 1e-8: lin[k] = [v['kind'], round(c1.real, 6)]
        if abs(c2) > 1e-8: quad[k] = [v['kind'], round(c2.real, 6)]
    res['order8_two_body_linear_in_J'] = lin; res['order8_two_body_quadratic_in_J'] = quad
    out[q] = res
    print('q', q, 'L', res['L'])
    print('  order-6 change - P4 W P4:', res['order6_minus_PWP'])
    print('  one-body changes (orders 6,7,8):', res['onebody_change'])
    print('  order-6 two-body non-diagonal:', ex6)
    print('  order-7 out of N=2, L-stable (', len(stable), '):', stable)
    print('  order-8 linear in J:', lin)
    print('  order-8 quadratic in J:', quad)
json.dump(out, open('direct_summary.json', 'w'), indent=1)
