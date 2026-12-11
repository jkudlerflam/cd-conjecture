"""q=1 range-7 construction, complete jet set and checks.
Seeds (order 3, N-odd, range 7):  Wa = lam_a (b_x b+_{x+1} b+_{x+2} b+_{x+4} n_{x+5} b+_{x+6} + h.c.)
                                   Wb = lam_b (b_{x+2} b_{x+4} b_{x+5} b_{x+6} b+_{x+8} + h.c.)
plus a direct order-6 range-7 counter-jet C6 removing every order-6 change of span <= 7.  Reports the final
order-6 change (all N), orders 4,5, and h7, h8 (classification), and dumps the jets."""
import sys, json, time
import numpy as np
from rmicro import *
from seeds import SEEDS
from onshell6 import read, TwoBody
from counter import fit_counter, union_span, span_report
from analyze import classify_matrix, two_body

q, m, R = 1, 4, 7
L = int(sys.argv[1]); la = float(sys.argv[2]); lb = float(sys.argv[3]); order = int(sys.argv[4]) if len(sys.argv) > 4 else 8
t0 = time.time()
Jd = default_jets(q)
_, sd = SEEDS['q1_C2x']
Wa, Wb = sd[3]
seeds = {3: [la * Wa, lb * Wb]}
w0, F0, _ = hierarchy_H(build(L, Jd, {}, 6))
w, F, info = hierarchy_H(build(L, Jd, seeds, 6))
assert (w == w0).all()
dn = lambda M: M.toarray() if hasattr(M, 'toarray') else np.asarray(M)
out = dict(L=L, lam_a=la, lam_b=lb, info=info,
           order4_change=maxabs(dn(F[0]) - dn(F0[0])), order5_change=maxabs(dn(F[1]) - dn(F0[1])))
D6 = dn(F[2]) - dn(F0[2])
S = union_span(w, L)
mask = S <= R
C6, res = fit_counter(L, q, w, np.where(mask, D6, 0), R, parity=0, mask=mask)
out['C6_fit_residual_on_span_le_R'] = res
extra = {3: seeds[3], 6: [C6]}
# full effective operator with metric, orders 6..order
wd, hd, *_ = heff_H(lambda e: build(L, Jd, {}, order, e), order)
wj, hj, A, B, inf2 = heff_H(lambda e: build(L, Jd, extra, order, e), order)
assert (wd == wj).all()
out['herm_err'] = inf2['herm_err']; out['F4'] = inf2['F4']; out['F5'] = inf2['F5']
for j in range(len(hj)):
    D = hj[j] - hd[j]
    cls, ob = classify_matrix(wj, D, L, m)
    els, one = span_report(wj, D, L, m)
    out[f'order{6 + j}'] = dict(max=maxabs(D), classes=cls, onebody=ob,
                                two_body={k: v for k, v in two_body(wj, D, L, m).items()})
    print(f'order {6 + j}: max change {maxabs(D):.4g}', cls, 'one-body', ob, flush=True)
    if j == 0:
        print('   two-body:', {k: (v['kind'], np.round(v['mean'], 6)) for k, v in out['order6']['two_body'].items()})
        # N=3 non-diagonal elements of the order-6 change
        nn = np.array([bin(int(s)).count('1') for s in wj])
        r_, c_ = np.nonzero(np.abs(D) > 1e-8)
        n3 = [(sorted([k for k in range(L) if int(wj[c]) >> k & 1]), sorted([k for k in range(L) if int(wj[r]) >> k & 1]),
               round(D[r, c].real, 8)) for r, c in zip(r_, c_) if nn[r] == 3 and r != c]
        out['order6_N3_offdiag'] = n3
        print('   N=3 off-diagonal order-6 elements:', n3[:8], '... total', len(n3))
np.save(f'final_q1_C6_L{L}.npy', C6)
# dilute two-body physics of the final order-6 operator
data = read(wj, hj[0], hd[0], L, q)
tb = TwoBody(data)
out['twobody'] = dict(t=data['t'], V=data['V'], paths={r: [[d1, d2, [a.real, a.imag], g] for d1, d2, a, g in p] for r, p in data['paths'].items()},
                      ratio=[tb.ratio(P) for P in (0.0, 1.0, 2.0)], lowest=tb.lowest(), Jc_scale=tb.Jc())
print('two-body:', out['twobody'])
out['time_s'] = time.time() - t0
json.dump(out, open(f'final_q1_L{L}_la{la}_lb{lb}.json', 'w'), indent=1, default=str)
print('time', out['time_s'])
