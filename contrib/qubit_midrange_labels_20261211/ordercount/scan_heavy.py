"""Enumerate all heavy-defect level-0 gadgets with R <= Rmax for a branch and test each in the hierarchy:
orders <= 5 unchanged, and which order-6 classes change (looking for gadgets with exchange but no N-changing,
one-body or N_a-changing side effects).  Usage: python scan_heavy.py q Rmax L"""
import itertools, json, sys
import numpy as np
from kin import branch, exchanges, hull
from heavy import inP, dist
from verify import micro, default_jets, pattern_op, levels, classify, table, kind

q = int(sys.argv[1]); Rmax = int(sys.argv[2]); L = int(sys.argv[3])
m = 4 if q == 1 else 3
lev, o = branch(m)
ex = [e for e in exchanges(m, lev, 11, 2) if (e[1][1] - e[1][0]) % m != (e[1][0] - e[1][1]) % m][:4]
cands = []
for s, c, cp in ex:
    lo = min(c[0], cp[0]) - 3; hi = max(c[-1], cp[-1]) + 3
    for n in range(2, 7):
        for r in itertools.combinations(range(lo, hi + 1), n):
            if inP(r):
                continue
            adj = {x for x in r if x + 1 in r or x - 1 in r}
            W1 = (set(c) ^ set(r)) | adj; W2 = (set(cp) ^ set(r)) | adj
            if max(hull(W1), hull(W2)) > Rmax:
                continue
            r1 = [x for x in r if min(W1) <= x <= max(W1)]; r2 = [x for x in r if min(W2) <= x <= max(W2)]
            if dist(r1) < 3 or dist(r2) < 3:
                continue
            cands.append((c, cp, r, (min(W1), max(W1)), (min(W2), max(W2))))
print(len(cands), 'candidates', flush=True)
H0 = micro.microscopic(L, default_jets(q), 6); a = levels(H0)
out = []
for c, cp, r, W1, W2 in cands:
    H1 = [h.copy() for h in H0]
    H1[3] = (H1[3] + pattern_op(L, 1.0, W1, [x for x in c if W1[0] <= x <= W1[1]], [x for x in r if W1[0] <= x <= W1[1]])
             + pattern_op(L, 1.0, W2, [x for x in r if W2[0] <= x <= W2[1]], [x for x in cp if W2[0] <= x <= W2[1]])).tocsr()
    try:
        b = levels(H1)
    except AssertionError as e:
        out.append(dict(c=c, cp=cp, r=r, ok=False)); continue
    low = max(np.abs(b['S'][k] - a['S'][k]).max() for k in range(1, 6))
    D = b['F'][2] - a['F'][2]
    cls = classify(a['P4'], D, L, m)
    T = table(a['P4'], D, L, N=2)
    exch = {str(k): float(np.mean(v).real) for k, v in T.items() if kind(k, m) == 'two_body_exchange'}
    bad = {k: v for k, v in cls.items() if '->' in k or 'Na_changing' in k or k.startswith('N1_') and k != 'N1_diag'}
    rec = dict(c=list(c), cp=list(cp), r=list(r), W1=W1, W2=W2, low_change=float(low), exchange=exch, bad=bad)
    out.append(rec)
    print(rec, flush=True)
json.dump(out, open('scan_heavy_q%d_R%d_L%d.json' % (q, Rmax, L), 'w'), indent=1)
