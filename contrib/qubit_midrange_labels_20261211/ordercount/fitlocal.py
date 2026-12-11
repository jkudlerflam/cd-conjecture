"""Is the order-6 side effect of a gadget the P4-compression of a range-R operator (hence cancellable by a direct
order-6 jet of range R)?  Splits the change into the parts linear/quadratic in each leg and fits each to
sum_x |u><v| over blockade-free R-site patterns (least squares on the full P4 block, all N).
Usage: python fitlocal.py GADGET L R"""
import sys, json, time, itertools
import numpy as np
from verify import GADGETS, micro, default_jets, pattern_op, levels, table, kind

name = sys.argv[1]; L = int(sys.argv[2]); R = int(sys.argv[3])
q, jets = GADGETS[name]; m = 4 if q == 1 else 3
t0 = time.time()
H0 = micro.microscopic(L, default_jets(q), 6); a0 = levels(H0)
P4 = a0['P4']; F0 = a0['F'][2]


def d6(amps):
    H = [h.copy() for h in H0]
    for (k, amp, win, ins, outs), s in zip(jets, amps):
        if s:
            H[k] = (H[k] + pattern_op(L, s * amp, win, ins, outs)).tocsr()
    return levels(H)['F'][2] - F0


Da = d6([1, 0]); Db = d6([0, 1]); Dab = d6([1, 1]) - Da - Db
pats = [p for p in range(1 << R) if not (p & (p >> 1))]
idx = {s: i for i, s in enumerate(P4)}
cols = []
s_all = P4
for u in pats:
    for v in pats:
        if u > v:
            continue
        uo = [j for j in range(R) if u >> j & 1]; vo = [j for j in range(R) if v >> j & 1]
        # pattern_op adds h.c.; for u==v it doubles: fine for fitting
        M = pattern_op(L, 1.0, (0, R - 1), vo, uo)[P4][:, P4].toarray()
        cols.append(M.ravel())
        if u != v:
            M2 = pattern_op(L, 1j, (0, R - 1), vo, uo)[P4][:, P4].toarray()
            cols.append(M2.ravel())
A = np.array(cols).T
Ar = np.vstack([A.real, A.imag])
rep = dict(name=name, L=L, R=R, nbasis=A.shape[1], dimP4=len(P4))
for lab, D in (('linear+quadratic in leg a', Da), ('linear+quadratic in leg b', Db), ('bilinear ab', Dab)):
    bvec = np.concatenate([D.ravel().real, D.ravel().imag])
    c, *_ = np.linalg.lstsq(Ar, bvec, rcond=None)
    res = D - (A @ c).reshape(D.shape)
    T = table(P4, res, L, N=2, tol=1e-7)
    rep[lab] = dict(norm=float(np.abs(D).max()), residual=float(np.abs(res).max()),
                    residual_two_body={str(k): [kind(k, m), float(np.mean(v).real)] for k, v in T.items()})
    print(lab, rep[lab], flush=True)
rep['time_s'] = time.time() - t0
json.dump(rep, open('fitlocal_%s_L%d_R%d.json' % (name, L, R), 'w'), indent=1)
print(rep['time_s'])
