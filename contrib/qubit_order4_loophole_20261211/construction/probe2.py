"""Task 1b: order-1 jets a1, b1, p1 (and order-2 p2) with order-2 one-body counterterms (u2,t2,f2,scalar)."""
import sys, json
from core import *
q = int(sys.argv[1]); L = int(sys.argv[2])
dirs = [('p1', {1: {'p': 0.1}}), ('p1i', {1: {'p': 0.1j}}), ('p1_0.2', {1: {'p': 0.2}}),
        ('a1', {1: {'a': 0.1}}), ('a1i', {1: {'a': 0.1j}}), ('b1', {1: {'b': 0.1}}), ('b1i', {1: {'b': 0.1j}}),
        ('a1b1 scale', {1: {'a': 0.1, 'b': -0.1}}), ('a1 up b1 down', {1: {'a': 0.1, 'b': 0.1}}),
        ('t1', {1: {'t': 0.1}}), ('f1', {1: {'f': 0.1}}), ('u1', {1: {'u': 0.1}})]
J0, o0, r0 = prepare(L, q, {})
base = two_body_diag(L, o0['P2'], o0['K'][2])
out = {}
for name, ex in dirs:
    try:
        J, o, rep = prepare(L, q, ex, do_ct2=True)
    except AssertionError as e:
        print(name, 'not PD', e); continue
    info = {k: rep.get(k) for k in ('res2', 'order1_on_P', 'order2_on_P_change', 'P2_same', 'res3', 'res4_N01')}
    if rep['ok']:
        d = two_body_diag(L, o['P2'], o['K'][2])
        print(name, {g: round(v[0], 6) for g, v in d.items()}, 'off', {g: round(v[1], 6) for g, v in d.items() if v[1] > 1e-9}, info, flush=True)
        out[name] = dict(info=info, diag={g: v[0] for g, v in d.items()}, off={g: v[1] for g, v in d.items()})
    else:
        print(name, 'not admissible', info, flush=True)
json.dump(out, open(f'probe2_q{q}_L{L}.json', 'w'), indent=1, default=str)
