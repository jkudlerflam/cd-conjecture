"""List the order-6 changes of a gadget (one translate each), with their span; used to see which side effects
have range <= R (cancellable by a direct order-6 jet) and which exceed R."""
import sys, numpy as np
from verify import *

name = sys.argv[1]; L = int(sys.argv[2])
q, jets = GADGETS[name]; m = 4 if q == 1 else 3
H0 = micro.microscopic(L, default_jets(q), 6); H1 = [h.copy() for h in H0]
for (k, amp, win, ins, outs) in jets:
    H1[k] = (H1[k] + pattern_op(L, amp, win, ins, outs)).tocsr()
a = levels(H0); b = levels(H1)
D = b['F'][2] - a['F'][2]; w = a['P4']
seen = set()
def occ(s): return [j for j in range(L) if s >> j & 1]
def canon(sa, sb):
    best = None
    for t in range(L):
        ra = sorted((x - t) % L for x in occ(sa)); rb = sorted((x - t) % L for x in occ(sb))
        key = (tuple(ra), tuple(rb))
        best = key if best is None or key < best else best
    return best
def span(sa, sb):
    pts = set(occ(sa)) ^ set(occ(sb))
    if not pts: return 0
    # minimal arc covering changed sites on ring
    p = sorted(pts); gaps = [(p[(i+1) % len(p)] - p[i]) % L for i in range(len(p))]
    return L - max(gaps) + 1
rows = []
for i, j in zip(*np.nonzero(np.abs(D) > 1e-9)):
    key = canon(w[i], w[j])
    if key in seen: continue
    seen.add(key)
    rows.append((nb(w[j]), nb(w[i]), span(w[i], w[j]), key, round(D[i, j].real, 6)))
for r in sorted(rows): print(r)
