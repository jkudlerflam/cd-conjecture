"""Complete range-R construction for a named two-step composite (seeds.SEEDS[name], both at order 3, amplitudes la, lb):
lower-order direct counter-jets (composite.run) + a direct order-6 range-R counter-jet C6 that removes every
order-6 change of span <= R.  Reports the final orders 6..8 change (all N), the dilute two-body physics and saves
all local jet matrices (npz)."""
import sys, json, time
import numpy as np
from rmicro import *
from seeds import SEEDS
from composite import run
from counter import fit_counter, union_span, span_report
from analyze import classify_matrix, two_body
from onshell6 import read, TwoBody

name = sys.argv[1]; L = int(sys.argv[2]); R = int(sys.argv[3]); la = float(sys.argv[4]); lb = float(sys.argv[5])
order = int(sys.argv[6]) if len(sys.argv) > 6 else 8
q, sd = SEEDS[name]; m = 4 if q == 1 else 3
t0 = time.time()
Jd = default_jets(q)
Wa, Wb = sd[3]
rep, extra = run(q, L, {3: [la * Wa, lb * Wb]}, R, verbose=False)
out = dict(name=name, L=L, R=R, lam_a=la, lam_b=lb, composite={k: v for k, v in rep.items() if k != 'span_gt_R'})
w, F, info = hierarchy_H(build(L, Jd, extra, 6))
w0, F0, _ = hierarchy_H(build(L, Jd, {}, 6))
dn = lambda M: M.toarray() if hasattr(M, 'toarray') else np.asarray(M)
D6 = dn(F[2]) - dn(F0[2])
mask = union_span(w, L) <= R
C6, res = fit_counter(L, q, w, np.where(mask, D6, 0), R, parity=0, mask=mask)
out['C6_fit_residual_on_span_le_R'] = res
extra.setdefault(6, []).append(C6)
wd, hd, *_ = heff_H(lambda e: build(L, Jd, {}, order, e), order)
wj, hj, A, B, inf2 = heff_H(lambda e: build(L, Jd, extra, order, e), order)
assert (wd == wj).all()
out['herm_err'] = inf2['herm_err']; out['F4'] = inf2['F4']; out['F5'] = inf2['F5']
nn = np.array([bin(int(s)).count('1') for s in wj])
for j in range(len(hj)):
    D = hj[j] - hd[j]
    cls, ob = classify_matrix(wj, D, L, m)
    els, one = span_report(wj, D, L, m)
    out[f'order{6 + j}'] = dict(max=maxabs(D), classes=cls, onebody=ob, two_body=two_body(wj, D, L, m),
                                n_connected_N2=len(els))
    print(f'order {6 + j}: max change {maxabs(D):.4g}', cls, 'one-body', ob, flush=True)
    if j == 0:
        print('   two-body:', {k: (v['kind'], np.round(v['mean'], 6)) for k, v in out['order6']['two_body'].items()})
        r_, c_ = np.nonzero(np.abs(D) > 1e-8)
        n3 = [(sorted([k for k in range(L) if int(wj[c]) >> k & 1]), sorted([k for k in range(L) if int(wj[r]) >> k & 1]),
               round(D[r, c].real, 8)) for r, c in zip(r_, c_) if nn[r] >= 3 and r != c]
        out['order6_N3plus_offdiag'] = n3
        print('   N>=3 off-diagonal order-6 elements:', n3[:6], '... total', len(n3))
data = read(wj, hj[0], hd[0], L, q)
tb = TwoBody(data)
out['twobody'] = dict(t=data['t'], V=data['V'], paths={r: [[d1, d2, [a.real, a.imag], g] for d1, d2, a, g in p] for r, p in data['paths'].items()},
                      ratio=[tb.ratio(P) for P in (0.0, 1.0, 2.0)], lowest=tb.lowest(), Jc_scale=tb.Jc())
print('two-body:', json.dumps(out['twobody'], default=str)[:1500])
np.savez(f'final_{name}_L{L}_jets.npz', **{f'order{k}_{i}': wmat for k, ws in extra.items() for i, wmat in enumerate(ws)})
out['jets'] = {k: [int(round(np.log2(wm.shape[0]))) for wm in ws] for k, ws in extra.items()}
out['time_s'] = time.time() - t0
json.dump(out, open(f'final_{name}_L{L}_la{la:.4f}_lb{lb:.4f}.json', 'w'), indent=1, default=str)
print('jet ranges per order:', out['jets'], 'time', out['time_s'])
