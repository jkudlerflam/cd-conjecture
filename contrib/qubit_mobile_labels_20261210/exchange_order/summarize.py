"""Collect the key numbers of EXCHANGE.md from the committed JSON outputs into summary.json."""
import json, glob
S = {}
for q in (1, 3):
    d = json.load(open(f'default_q{q}_order9.json'))
    S[f'q{q}_order8_exchange_by_L'] = {r['L']: [(e['g_d1_d2'], e['amp']) for e in r['orders']['8'].get('two_body_exchange', [])] for r in d['runs']}
    S[f'q{q}_order8_N1_hops_by_L'] = {r['L']: r['orders']['8']['N1_hops'] for r in d['runs']}
    S[f'q{q}_order6_7_9_N2_nonconserving'] = {r['L']: {o: [k for k in r['orders'][o] if k not in ('N1_hops', 'number_changing_blocks')] for o in ('6', '7', '9')} for r in d['runs']}
    o = json.load(open(f'onshell_q{q}.json'))
    S[f'q{q}_onshell_R'] = [(r['P'], r['k'], round(r['R'], 6)) for r in o['rows']]
    for f in sorted(glob.glob(f'scan_q{q}_*fit6*.json')):
        rows = json.load(open(f)); ok = [r for r in rows if r.get('ok')]
        ex8 = sorted({(tuple(k), round(v[0], 8), round(v[1], 8)) for r in ok for k, v in r['order8']['exchange']})
        S[f] = dict(n=len(rows), admissible=len(ok), inadmissible=[r['name'] for r in rows if not r.get('ok')],
                    order6_exchange=[r['name'] for r in ok if r['order6']['exchange']],
                    order7_exchange=[r['name'] for r in ok if r['order7']['exchange']], order8_exchange_set=ex8)
    for f in sorted(glob.glob(f'alphacheck_q{q}_*.json')):
        rows = json.load(open(f))
        S[f] = dict(max_residual=max(r['residual'] for r in rows if r['ok']),
                    max_Dm_minus_g2t=max(abs(r['Dm_coeff']-r['g2_over_t']) for r in rows if r['ok']))
    for f in sorted(glob.glob(f'k7second_q{q}_L*.json')):
        S[f] = json.load(open(f))['numerator_exchange']
    for f in sorted(glob.glob(f'exact_check_q{q}_*.json')):
        S[f] = json.load(open(f))['rows']
json.dump(S, open('summary.json', 'w'), indent=1, default=str)
print(json.dumps({k: v for k, v in S.items() if 'fit6' in k or 'alphacheck' in k}, indent=0, default=str)[:3000])
