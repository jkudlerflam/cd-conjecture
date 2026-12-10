"""Jet scan: single directions at orders 3..7 and random combinations (amplitude lam).
For each admissible jet: classify order-6 and order-7 (Hermitian, metric-checked) and order-8
two-particle elements; record exchange elements."""
import numpy as np, json, sys, os
from jets import admissible
from effective import heff
from classify import table, kind

q = int(sys.argv[1]); m = 4 if q == 1 else 3; L = int(sys.argv[2]); lam = float(sys.argv[3])
order = int(sys.argv[4]) if len(sys.argv) > 4 else 8
FIT6 = len(sys.argv) > 5 and sys.argv[5] == "fit6"
ONLYRANDOM = len(sys.argv) > 6 and sys.argv[6] == "random"
keys = [('v', 1.), ('p', 1.), ('p', 1j), ('a', 1.), ('a', 1j), ('b', 1.), ('b', 1j)]
onebody = [('u', 1.), ('t', 1.), ('t', 1j), ('f', 1.), ('f', 1j)]
KS = (1, 2) if 'low' in sys.argv else (3, 4, 5, 6, 7)
dirs = [({k: {key: val*lam}}, f'{k}:{key}={val*lam}') for k in KS for key, val in keys]
if 'low' not in sys.argv:
    dirs += [({k: {key: val*lam}}, f'{k}:{key}={val*lam} (one-body)') for k in (6, 7) for key, val in onebody]
rng = np.random.default_rng(1)
for r in range(6):
    ex = {}
    for k in ((1, 2, 3, 4, 5, 6, 7) if 'low' in sys.argv else (3, 4, 5, 6, 7)):
        if k <= 2:   # order-1 a, b, p and order-2 p are inadmissible (change the order-2 constraint)
            ex[k] = {key: lam*(rng.normal() + (1j*rng.normal() if key != 'v' else 0)) for key in ('v' if k == 1 else 'vab')}
            continue
        ex[k] = {key: lam*(rng.normal() + (1j*rng.normal() if key not in 'vu' else 0)) for key in 'vpab'}
        if k >= 6:
            ex[k].update({key: lam*(rng.normal()+(1j*rng.normal() if key != 'u' else 0)) for key in 'uf'})
    dirs.append((ex, f'random{r}'))


def summarize(w, M):
    T = table(w, M, L); kinds = {}; exch = []
    for key, amps in T.items():
        kd = kind(key, m); kinds[kd] = kinds.get(kd, 0)+1
        if kd == 'two_body_exchange':
            a = complex(np.mean(amps)); exch.append([list(key), [a.real, a.imag]])
    nn = np.array([bin(int(s)).count('1') for s in w])
    nchg = float(max(np.abs(M[np.ix_(nn == a, nn == b)]).max(initial=0) for a in range(6) for b in range(6)
                     if a != b and (nn == a).any() and (nn == b).any()))
    return dict(kinds=kinds, exchange=sorted(exch), max_number_changing=nchg)


results = []
if ONLYRANDOM:
    dirs = [d for d in dirs if d[1].startswith('random')]
for ex, name in dirs:
    row = dict(name=name, jets={str(k): {kk: str(v) for kk, v in d.items()} for k, d in ex.items()})
    try:
        J, rep = admissible(L, q, ex, fit6=FIT6)
    except AssertionError as e:
        row['error'] = 'leading block not positive definite: '+str(e); results.append(row); print(row, flush=True); continue
    row.update({kk: v for kk, v in rep.items() if not kk.startswith('ct')})
    if rep.get('ok'):
        w, h, A, B, info = heff(L, J, order, check_quadratic=False)
        row['metric_order7'] = info['metric_norms'][0]
        row['herm_err'] = info['herm_err']
        for j, M in enumerate(h):
            row[f'order{6+j}'] = summarize(w, M)
    results.append(row)
    print(name, rep.get('ok'), rep.get('res6_after_onebody_fit'), {f'o{6+j}': (row.get(f'order{6+j}', {}).get('exchange')) for j in range(3)}, flush=True)
json.dump(results, open(f'scan_q{q}_L{L}_lam{lam}' + ('_fit6' if FIT6 else '') + ('_low' if 'low' in sys.argv else '') + ('_random' if ONLYRANDOM else '') + '.json', 'w'), indent=1)
