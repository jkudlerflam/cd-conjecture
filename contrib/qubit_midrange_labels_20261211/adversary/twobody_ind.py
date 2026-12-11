"""Priority 4: independent two-body threshold J_b from the MICROSCOPIC eps^6 operator (own hierarchy), not from
manybody/model.py.  Extract N=1 and N=2 matrix elements of h6 on P4 at ring L0, embed them translation-invariantly in a
long ring (two-particle sector, relative coordinate up to Lbig), add the derived/direct exchange J, and find the J at
which E2_min < 2*E1_min (bound unlike pair at the threshold)."""
import sys, json, numpy as np
from scipy.sparse.linalg import eigsh
from scipy import sparse
import advhier
from advhier import heff, occ

q = int(sys.argv[1]); L0 = int(sys.argv[2]); m = 3 if q == 3 else 4
t = 128/3 if q == 3 else 1.0
w, h, info = heff(L0, q, {})
H6 = h[0].real
N = np.array([bin(int(x)).count('1') for x in w]); idx = {int(x): i for i, x in enumerate(w)}
# one-body: hops d -> amplitude, onsite e1
i0 = idx[1]
hop = {}
for d in range(-(L0 // 2) + 1, L0 // 2):
    j = idx.get(1 << (d % L0))
    if j is not None and abs(H6[j, i0]) > 1e-10: hop[d] = H6[j, i0]
e0 = H6[idx[0], idx[0]] if 0 in idx else 0.
print('vacuum', e0, 'one-body', hop)
# two-body table: (g, d1, d2) -> amp for pairs {0,g} with g <= gmax (min gap)
gmax = L0 // 2
two = {}
for g in range(1, gmax + 1):
    s = 1 | (1 << g)
    if s not in idx: continue
    j = idx[s]
    for i in np.flatnonzero(np.abs(H6[:, j]) > 1e-10):
        if N[i] != 2: continue
        a, b = occ(int(w[i]), L0)
        # match moved particles (choose assignment with minimal displacement)
        best = None
        for (y1, y2) in ((a, b), (b, a)):
            d1 = (y1 - 0 + L0 // 2) % L0 - L0 // 2; d2 = (y2 - g + L0 // 2) % L0 - L0 // 2
            c = abs(d1) + abs(d2)
            if best is None or c < best[0]: best = (c, d1, d2)
        two[(g, best[1], best[2])] = H6[i, j]
print('two-body classes (g,d1,d2):', {k: round(v, 4) for k, v in sorted(two.items()) if k[0] <= 9})
json.dump(dict(hop={str(k): v for k, v in hop.items()}, two={str(k): v for k, v in two.items()}, e0=e0),
          open(f'h6_q{q}_L{L0}.json', 'w'), indent=1)
