"""Task 1a: which single jet directions (orders 1..3, admissible on P) change the order-4 two-body entries on P2."""
import sys, json, time
from core import *
q = int(sys.argv[1]); L = int(sys.argv[2]); lam = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
keys = [('v', 1.), ('u', 1.), ('t', 1.), ('t', 1j), ('f', 1.), ('f', 1j), ('p', 1.), ('p', 1j), ('a', 1.), ('a', 1j), ('b', 1.), ('b', 1j)]
J0, o0, r0 = prepare(L, q, {})
base = two_body_diag(L, o0['P2'], o0['K'][2])
print('default', {g: round(v[0], 6) for g, v in base.items()}, r0['res4_N01'])
res = {'default': base, 'dirs': []}
for k in (1, 2, 3):
    for key, val in keys:
        t0 = time.time()
        try:
            J, o, rep = prepare(L, q, {k: {key: val*lam}})
        except AssertionError as e:
            print(k, key, val, 'order-2 block not PD', e); res['dirs'].append(dict(order=k, key=key, error=str(e))); continue
        row = dict(order=k, key=key, val=str(val*lam), ok=rep['ok'], o1=rep['order1_on_P'], o2=rep['order2_on_P_change'])
        if rep['ok']:
            d = two_body_diag(L, o['P2'], o['K'][2])
            row['diag'] = {g: v[0] for g, v in d.items()}; row['offdiag'] = {g: v[1] for g, v in d.items()}
            row['res4_N01'] = rep['res4_N01']
            print(k, key, val, {g: round(v[0]-base[g][0], 6) for g, v in d.items()}, 'off', {g: round(v[1], 6) for g, v in d.items() if v[1] > 1e-9}, 'res4', rep['res4_N01'], flush=True)
        else:
            print(k, key, val, 'not admissible', rep['order1_on_P'], rep['order2_on_P_change'], rep['P2_same'], flush=True)
        res['dirs'].append(row)
json.dump(res, open(f'probe1_q{q}_L{L}.json', 'w'), indent=1, default=str)
