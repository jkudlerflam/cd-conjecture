"""Numerical test of saturated multi-leg routes (from routes.py) in the full nested Schur hierarchy.

For a route c -> r1 -> ... -> c' each leg a->b of order k becomes the pattern jet amp*|b><a| on its window (+h.c.).
Branch restoration with range-R counterterms (blockade-free R-site patterns, P->P):
  order 2: change of S2 on P2 rows (all of P as columns)      -> fit, subtract as order-2 jet
  order 3: K3 on P2                                            -> fit
  order 4: change of K4 on P4 rows (P2 columns); the L2 block may change (shell propagation is allowed)
  order 5: F5 on P4
Then P2, P4 unchanged and the shells positive definite are checked, and the order-6 change on P4 is decomposed as
(range-R operator) + (diagonal of any range) + (bare two-body exchange of span > R) + residual.
'clean' = exchange present and residual (off-diagonal) < 1e-8.
Usage: python rscan.py q R L [per_type=2] [amp=0.5]"""
import sys, os, json, time, random
import numpy as np
from scipy import sparse
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'ordercount'))
from verify import micro, default_jets, pattern_op, schur, table, kind, classify
from micro import schur_block

q = int(sys.argv[1]); R = int(sys.argv[2]); L = int(sys.argv[3])
per = int(sys.argv[4]) if len(sys.argv) > 4 else 2; AMP = float(sys.argv[5]) if len(sys.argv) > 5 else 0.5
m = 4 if q == 1 else 3
t0 = time.time()


def stages(H, tol=1e-9):
    d0 = np.asarray(H[0].diagonal()).real
    keep = np.flatnonzero(np.abs(d0) < tol); P = np.arange(1 << L)[keep]
    S = [s.toarray() if sparse.issparse(s) else np.asarray(s) for s in schur(H, keep)][2:]
    k2 = np.flatnonzero(np.abs(S[0]).max(axis=1) < tol)
    out = dict(P=P, S2=S[0], k2=k2, P2=P[k2])
    try:
        K, g2 = schur_block(S, k2)
    except AssertionError:
        out['K'] = None; return out
    out['K'] = K; out['gap2'] = g2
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


def reps(states):
    out = []
    for i, s in enumerate(states):
        s = int(s)
        if s == min(((s >> t) | (s << (L - t))) & ((1 << L) - 1) for t in range(L)):
            out.append(i)
    return np.array(out)


_A = {}
def fit(target, rows, cols, tag):
    """least-squares fit of target (rows x cols block) by compressions of the range-R basis; uses
    translation representatives of the columns (or rows if the columns are many)."""
    ci = reps(cols)
    if tag not in _A:
        A = np.array([op[rows][:, cols[ci]].toarray().ravel() for op in ops]).T
        _A[tag] = np.vstack([A.real, A.imag])
    Ar = _A[tag]
    tg = target[:, ci]
    b = np.concatenate([tg.ravel().real, tg.ravel().imag])
    c, *_ = np.linalg.lstsq(Ar, b, rcond=None)
    M = sum(cc * op for cc, op in zip(c, ops) if abs(cc) > 1e-14)
    res = target - (M[rows][:, cols].toarray() if not np.isscalar(M) else 0)
    return M, float(np.abs(res).max(initial=0)), res


H0 = micro.microscopic(L, default_jets(q), 6)
d0 = stages(H0); P = d0['P']; P2 = d0['P2']; P4 = P2[d0['k4']]
S2def = d0['S2']; K4def = d0['K'][2]; F6def = d0['F'][2]
k2 = d0['k2']; k4 = d0['k4']


def analyze(legs, amp):
    H = [h.copy() for h in H0]
    for (k, win, ins, outs) in legs:
        H[k] = (H[k] + pattern_op(L, amp, win, ins, outs)).tocsr()
    rec = {}
    if H[1] is not None:
        pass
    for k in (2, 3, 4, 5):
        d = stages(H)
        if k == 2:
            tgt = (d['S2'] - S2def)[k2]; rows, cols = P2, P
        else:
            if d['K'] is None:
                return dict(rec, ok=False, why='S2 shell not PD before order %d' % k)
            if not np.array_equal(d['P2'], P2):
                return dict(rec, ok=False, why='P2 changed')
            if k == 3:
                tgt = d['K'][1]; rows, cols = P2, P2
            elif k == 4:
                tgt = (d['K'][2] - K4def)[k4]; rows, cols = P4, P2
            else:
                if d['F'] is None or not np.array_equal(P2[d['k4']], P4):
                    return dict(rec, ok=False, why='P4 changed or L2 not PD')
                tgt = d['F'][1]; rows, cols = P4, P4
        v = float(np.abs(tgt).max(initial=0)); rec['viol%d' % k] = v
        if v > 1e-12:
            M, res, _ = fit(tgt, rows, cols, 'o%d' % k)
            rec['fitres%d' % k] = res
            if res > 1e-8:
                return dict(rec, ok=False, why='order %d violation not range-%d' % (k, R))
            H[k] = (H[k] - M).tocsr()
    d = stages(H)
    if d['K'] is None or d['F'] is None or not np.array_equal(d['P2'], P2) or not np.array_equal(P2[d['k4']], P4):
        return dict(rec, ok=False, why='final branch check failed')
    rec['check'] = [float(np.abs((d['S2'] - S2def)[k2]).max()), float(np.abs(d['K'][1]).max()),
                    float(np.abs((d['K'][2] - K4def)[k4]).max()), float(np.abs(d['F'][1]).max())]
    rec['gap2'] = d['gap2']; rec['gap4'] = d['gap4']
    D6 = d['F'][2] - F6def
    rec['D6_classes'] = classify(P4, D6, L, m)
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
        a = complex(np.mean(v)); xs[str(key)] = [round(a.real, 8), round(a.imag, 8), round(float(np.ptp(np.abs(v))), 8)]
        op = pattern_op(L, a, (lo, hi), ins, outs); X = op if X is None else X + op
    rec['exchange'] = xs
    Xc = X[P4][:, P4].toarray() if X is not None else 0
    Doff = D6 - Xc - np.diag(np.diag(D6))
    M, res, Rr = fit(Doff, P4, P4, 'o6')
    Rr = Rr - np.diag(np.diag(Rr))
    rec['offdiag_residual'] = float(np.abs(Rr).max())
    rec['residual_classes'] = classify(P4, Rr, L, m, tol=1e-8)
    Tr = table(P4, Rr, L, N=2, tol=1e-8)
    ob = [abs(np.mean(v)) for k_, v in Tr.items() if kind(k_, m) == 'one_body_residue_change']
    rec['residual_onebody_max'] = float(max(ob, default=0))
    rec['ok'] = True
    rec['clean'] = bool(xs) and rec['offdiag_residual'] < 1e-8
    return rec


data = json.load(open(os.path.join(HERE, 'routes_q%d_R%d.json' % (q, R))))
random.seed(1)
results = []
for pr in data['pairs'][:2]:
    bytype = {}
    for r in pr['examples']:
        bytype.setdefault((tuple(r['levels']), tuple(r['orders'])), []).append(r)
    for key, rs in bytype.items():
        rs = sorted(rs, key=lambda r: not r['grading_kept'])
        pick = rs[:per] if per > 0 else rs
        for r in pick:
            legs = []
            for a, b, k, w in zip(r['path'], r['path'][1:], r['orders'], r['windows']):
                legs.append((k, tuple(w), [x for x in a if w[0] <= x <= w[1]], [x for x in b if w[0] <= x <= w[1]]))
            rec = None
            for amp in (AMP, AMP / 4):
                try:
                    rec = analyze(legs, amp)
                except AssertionError as e:
                    rec = dict(ok=False, why='assert ' + str(e)[:60])
                rec['amp'] = amp
                if rec.get('ok') or 'PD' not in rec.get('why', ''):
                    break
            rec.update(c=pr['c'], cp=pr['cp'], levels=list(key[0]), orders=list(key[1]), path=r['path'],
                       windows=r['windows'], grading_kept=r['grading_kept'])
            results.append(rec)
            print(key, r['path'], 'grad' if r['grading_kept'] else 'nograd',
                  {k: rec.get(k) for k in ('ok', 'why', 'clean', 'exchange', 'offdiag_residual', 'residual_onebody_max')},
                  round(time.time() - t0), flush=True)
            json.dump(dict(q=q, R=R, L=L, per=per, time_s=time.time() - t0, results=results),
                      open(os.path.join(HERE, 'rscan_q%d_R%d_L%d.json' % (q, R, L)), 'w'), indent=1)
print('time', time.time() - t0)
