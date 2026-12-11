"""Composite gadget + order-by-order range-R counterterms.

Start from the default chain plus gadget jets.  For k = 3, 4, 5 fit the violation of the branch at that order
(K3 on P2, change of K4 on P2, F5 on P4) by the compression of a range-R operator (sum over translates of |u><v|,
u, v blockade-free R-site patterns) and add minus the fit as an order-k jet.  Then fit the order-6 change on P4 the
same way; whatever is not range-R (the residual) cannot be removed by any direct order-6 jet of range R.
If the residual contains a label exchange, range-R jets give eps^6 exchange with every other eps^6 change
(one-body, N-changing, N_a-changing) removable.
Usage: python cancel.py GADGET L R"""
import sys, json, time
import numpy as np
from scipy import sparse
from verify import GADGETS, micro, default_jets, pattern_op, schur, table, kind, classify
from micro import schur_block

name = sys.argv[1]; L = int(sys.argv[2]); R = int(sys.argv[3])
q, jets = GADGETS[name]; m = 4 if q == 1 else 3
t0 = time.time()


def stages(H, tol=1e-9):
    d0 = np.asarray(H[0].diagonal()).real
    keep = np.flatnonzero(np.abs(d0) < tol); P = np.arange(1 << L)[keep]
    S = [s.toarray() if sparse.issparse(s) else np.asarray(s) for s in schur(H, keep)][2:]
    k2 = np.flatnonzero(np.abs(S[0]).max(axis=1) < tol)
    K, _ = schur_block(S, k2)
    out = dict(P2=P[k2], K=K)
    lead = K[2]
    k4 = np.flatnonzero(np.abs(lead).max(axis=1) < tol)
    out['k4'] = k4
    try:
        F, g4 = schur_block(K[2:], k4); out['F'] = F; out['gap4'] = g4
    except AssertionError:
        out['F'] = None
    return out


H = micro.microscopic(L, default_jets(q), 6)
d = stages(H); P2 = d['P2']; P4 = P2[d['k4']]; K4def = d['K'][2]; F6def = d['F'][2]
for (k, amp, win, ins, outs) in jets:
    H[k] = (H[k] + pattern_op(L, amp, win, ins, outs)).tocsr()

pats = [p for p in range(1 << R) if not (p & (p >> 1))]
ops = []
for u in pats:
    for v in pats:
        if u > v:
            continue
        uo = [j for j in range(R) if u >> j & 1]; vo = [j for j in range(R) if v >> j & 1]
        ops.append(pattern_op(L, 1.0, (0, R - 1), vo, uo))
        if u != v:
            ops.append(pattern_op(L, 1j, (0, R - 1), vo, uo))


def reps(states):
    """indices of translation representatives (minimal rotation) among states"""
    out = []
    for i, s in enumerate(states):
        s = int(s); rots = [((s >> t) | (s << (L - t))) & ((1 << L) - 1) for t in range(L)]
        if s == min(rots):
            out.append(i)
    return np.array(out)


def fit(target, rows, cols):
    ci = reps(cols)
    A = np.array([op[rows][:, cols[ci]].toarray().ravel() for op in ops]).T
    tg = target[:, ci]
    Ar = np.vstack([A.real, A.imag]); b = np.concatenate([tg.ravel().real, tg.ravel().imag])
    c, *_ = np.linalg.lstsq(Ar, b, rcond=None)
    M = sum(cc * op for cc, op in zip(c, ops) if abs(cc) > 1e-14)
    res = target - (M[rows][:, cols].toarray() if not np.isscalar(M) else 0)
    return c, float(np.abs(res).max(initial=0)), res


def add(k, c):
    M = sum(ci * op for ci, op in zip(c, ops) if abs(ci) > 1e-14)
    H[k] = (H[k] - M).tocsr()


rep = dict(name=name, L=L, R=R, nbasis=len(ops))
d = stages(H)
assert np.array_equal(d['P2'], P2)
for k, getter in ((3, lambda d: (d['K'][1], P2, P2)), (4, lambda d: (d['K'][2] - K4def, P2, P2))):
    target, rows, cols = getter(d)
    ri = np.searchsorted(np.arange(1 << L)[np.abs(np.asarray(H[0].diagonal())) < 1e-9], rows)
    c, res, _ = fit(target, rows, cols)
    rep['order%d_violation' % k] = float(np.abs(target).max(initial=0)); rep['order%d_fit_residual' % k] = res
    print('order', k, 'violation', rep['order%d_violation' % k], 'residual after range-%d fit' % R, res, flush=True)
    add(k, c); d = stages(H)
target = d['F'][1]
rep['order5_violation'] = float(np.abs(target).max(initial=0))
c, res, _ = fit(target, P4, P4); rep['order5_fit_residual'] = res
print('order 5 violation', rep['order5_violation'], 'residual', res, flush=True)
add(5, c); d = stages(H)
assert np.array_equal(P2[d['k4']], P4)
rep['check_K3'] = float(np.abs(d['K'][1]).max()); rep['check_K4_change'] = float(np.abs(d['K'][2] - K4def).max())
rep['check_F5'] = float(np.abs(d['F'][1]).max()); rep['gap4'] = d['gap4']
D6 = d['F'][2] - F6def
rep['order6_change_classes'] = classify(P4, D6, L, m)
c, res, R6 = fit(D6, P4, P4)
rep['order6_nonlocal_residual'] = res
T = table(P4, R6, L, N=2, tol=1e-7)
rep['order6_residual_two_body'] = {str(k): [kind(k, m), float(np.mean(v).real), float(np.ptp(np.real(v)))] for k, v in T.items()}
rep['order6_residual_classes'] = classify(P4, R6, L, m, tol=1e-7)
# exact decomposition test: D6 = (range-R operator) + X, X = bare two-body exchange pattern operators
Tfull = table(P4, D6, L, N=2, tol=1e-9)
X = None; xs = {}
for key, v in Tfull.items():
    g, d1, d2 = key
    if kind(key, m) != 'two_body_exchange' or g + d2 - d1 < g or (g + d2 - d1 == g and d1 < 0):
        continue
    ins, outs = [0, g], [d1, g + d2]
    lo, hi = min(ins + outs), max(ins + outs)
    if hi - lo + 1 <= R:
        continue
    amp = complex(np.mean(v)); xs[str(key)] = [amp.real, amp.imag, hi - lo + 1]
    op = pattern_op(L, amp, (lo, hi), ins, outs)
    X = op if X is None else X + op
rep['exchange_ops'] = xs
if X is not None:
    Xc = X[P4][:, P4].toarray()
    c, res, R7 = fit(D6 - Xc, P4, P4)
    rep['D6_minus_exchange_nonlocal_residual'] = res
    rep['D6_minus_exchange_residual_classes'] = classify(P4, R7, L, m, tol=1e-8)
    print('D6 - X: residual after range-R fit', res, rep['D6_minus_exchange_residual_classes'], flush=True)
    # label-diagonal energies of any range are harmless: drop the diagonal and refit the off-diagonal part
    Doff = D6 - Xc - np.diag(np.diag(D6))
    c, res, R8 = fit(Doff, P4, P4)
    R8 = R8 - np.diag(np.diag(R8))
    rep['offdiag_nonlocal_residual'] = float(np.abs(R8).max())
    rep['offdiag_residual_classes'] = classify(P4, R8, L, m, tol=1e-8)
    T = table(P4, R8, L, N=2, tol=1e-8)
    rep['offdiag_residual_two_body'] = {str(k): [kind(k, m), float(np.mean(v).real)] for k, v in T.items()}
    print('offdiag(D6 - X): residual', rep['offdiag_nonlocal_residual'], rep['offdiag_residual_classes'], flush=True)
rep['time_s'] = time.time() - t0
print(json.dumps(rep, indent=1))
json.dump(rep, open('cancel_%s_L%d_R%d.json' % (name, L, R), 'w'), indent=1)
