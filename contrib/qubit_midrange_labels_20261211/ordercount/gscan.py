"""Systematic screen of two-jet composite gadgets at range R (all intermediate levels j=0,1,2; jets at order 3+j):
for each gadget, cancel the order-3,4,5 branch violations with range-R counterterms, then ask whether the order-6
change is (range-R operator) + (diagonal of any range) + (bare exchange of span > R).  'clean' = yes.
Usage: python gscan.py q R L [maxper]"""
import sys, json, time, itertools
import numpy as np
from scipy import sparse
from kin import branch, exchanges, level, defects, hull
from verify import micro, default_jets, pattern_op, schur, table, kind, classify
from micro import schur_block

q = int(sys.argv[1]); R = int(sys.argv[2]); L = int(sys.argv[3]); maxper = int(sys.argv[4]) if len(sys.argv) > 4 else 30
m = 4 if q == 1 else 3
lev, o = branch(m)
t0 = time.time()


def stages(H, tol=1e-9):
    d0 = np.asarray(H[0].diagonal()).real
    keep = np.flatnonzero(np.abs(d0) < tol); P = np.arange(1 << L)[keep]
    S = [s.toarray() if sparse.issparse(s) else np.asarray(s) for s in schur(H, keep)][2:]
    k2 = np.flatnonzero(np.abs(S[0]).max(axis=1) < tol)
    K, _ = schur_block(S, k2)
    out = dict(P2=P[k2], K=K)
    k4 = np.flatnonzero(np.abs(K[2]).max(axis=1) < tol); out['k4'] = k4
    try:
        out['F'], out['gap4'] = schur_block(K[2:], k4)
    except AssertionError:
        out['F'] = None
    return out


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
print('basis', len(ops), time.time() - t0, flush=True)


def reps(states):
    out = []
    for i, s in enumerate(states):
        s = int(s)
        if s == min(((s >> t) | (s << (L - t))) & ((1 << L) - 1) for t in range(L)):
            out.append(i)
    return np.array(out)


_A = {}
def fit(target, rows, cols, tag):
    ci = reps(cols)
    if tag not in _A:
        A = np.array([op[rows][:, cols[ci]].toarray().ravel() for op in ops]).T
        _A[tag] = (np.vstack([A.real, A.imag]), A)
    Ar, A = _A[tag]
    tg = target[:, ci]
    b = np.concatenate([tg.ravel().real, tg.ravel().imag])
    c, *_ = np.linalg.lstsq(Ar, b, rcond=None)
    M = sum(cc * op for cc, op in zip(c, ops) if abs(cc) > 1e-14)
    res = target - (M[rows][:, cols].toarray() if not np.isscalar(M) else 0)
    return M, float(np.abs(res).max(initial=0)), res


H0 = micro.microscopic(L, default_jets(q), 6)
d0 = stages(H0); P2 = d0['P2']; P4 = P2[d0['k4']]; K4def = d0['K'][2]; F6def = d0['F'][2]


def analyze(jets):
    H = [h.copy() for h in H0]
    for (k, win, ins, outs) in jets:
        H[k] = (H[k] + pattern_op(L, 1.0, win, ins, outs)).tocsr()
    rec = {}
    d = stages(H)
    if not np.array_equal(d['P2'], P2):
        return dict(ok=False, why='P2 changed')
    for k in (3, 4):
        tgt = d['K'][1] if k == 3 else d['K'][2] - K4def
        if np.abs(tgt).max() > 1e-12:
            M, res, _ = fit(tgt, P2, P2, 'P2')
            rec['fitres%d' % k] = res
            if res > 1e-8:
                return dict(rec, ok=False, why='order %d violation not range-R' % k)
            H[k] = (H[k] - M).tocsr()
        d = stages(H)
    if d['F'] is None or not np.array_equal(P2[d['k4']], P4):
        return dict(rec, ok=False, why='P4 changed')
    if np.abs(d['F'][1]).max() > 1e-12:
        M, res, _ = fit(d['F'][1], P4, P4, 'P4'); rec['fitres5'] = res
        if res > 1e-8:
            return dict(rec, ok=False, why='order 5 violation not range-R')
        H[5] = (H[5] - M).tocsr(); d = stages(H)
    D6 = d['F'][2] - F6def
    T = table(P4, D6, L, N=2, tol=1e-9)
    X = None; xs = {}
    for key, v in T.items():
        g, d1, d2 = key
        if kind(key, m) != 'two_body_exchange' or g + d2 - d1 < g or (g + d2 - d1 == g and d1 < 0):
            continue
        ins, outs = [0, g], [d1, g + d2]
        lo, hi = min(ins + outs), max(ins + outs)
        if hi - lo + 1 <= R:
            continue
        amp = complex(np.mean(v)); xs[str(key)] = round(amp.real, 6)
        op = pattern_op(L, amp, (lo, hi), ins, outs); X = op if X is None else X + op
    rec['exchange'] = xs
    Xc = X[P4][:, P4].toarray() if X is not None else 0
    Doff = D6 - Xc - np.diag(np.diag(D6))
    M, res, Rr = fit(Doff, P4, P4, 'P4')
    Rr = Rr - np.diag(np.diag(Rr))
    rec['offdiag_residual'] = float(np.abs(Rr).max())
    rec['residual_classes'] = classify(P4, Rr, L, m, tol=1e-8)
    rec['ok'] = True
    rec['clean'] = bool(xs) and rec['offdiag_residual'] < 1e-8
    return rec


ex = [e for e in exchanges(m, lev, 12, 2) if (e[1][1] - e[1][0]) % m != (e[1][0] - e[1][1]) % m][:6]
results = []
for j in (0, 1, 2):
    seen = set(); cands = []
    for s, c, cp in ex:
        lo = min(c[0], cp[0]) - 3; hi = max(c[-1], cp[-1]) + 3
        for n in range(1, int(__import__("os").environ.get("NMAX", "4")) + 1):
            for r in itertools.combinations(range(lo, hi + 1), n):
                if level(r, lev) != j:
                    continue
                d1 = set(c) ^ set(r); d2 = set(cp) ^ set(r)
                for (a1, b1) in defects(r, lev, j):
                    for (a2, b2) in defects(r, lev, j):
                        W1 = d1 | {a1, b1}; W2 = d2 | {a2, b2}
                        if max(hull(W1), hull(W2)) > R:
                            continue
                        w1 = (min(W1), max(W1)); w2 = (min(W2), max(W2))
                        jets = [(3 + j, w1, [x for x in c if w1[0] <= x <= w1[1]], [x for x in r if w1[0] <= x <= w1[1]]),
                                (3 + j, w2, [x for x in r if w2[0] <= x <= w2[1]], [x for x in cp if w2[0] <= x <= w2[1]])]
                        sh = min(w1[0], w2[0])
                        key = tuple((k, (a - sh, b - sh), tuple(x - sh for x in i), tuple(x - sh for x in oo)) for k, (a, b), i, oo in jets)
                        if key in seen:
                            continue
                        seen.add(key); cands.append((list(c), list(cp), list(r), jets))
    print('level', j, len(cands), 'candidates', flush=True)
    for c, cp, r, jets in cands[:maxper]:
        rec = analyze(jets)
        rec.update(level=j, c=c, cp=cp, r=r, jets=[[k, list(w), i, oo] for k, w, i, oo in jets])
        results.append(rec)
        print(j, c, cp, r, {k: rec.get(k) for k in ('ok', 'why', 'clean', 'exchange', 'offdiag_residual')}, flush=True)
json.dump(dict(q=q, R=R, L=L, time_s=time.time() - t0, results=results),
          open('gscan_q%d_R%d_L%d%s.json' % (q, R, L, __import__('os').environ.get('TAG', '')), 'w'), indent=1)
print('time', time.time() - t0)
