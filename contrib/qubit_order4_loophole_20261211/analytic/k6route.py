"""[numerical] Level-K (on P2 = gaps>=3, before eliminating the order-4 penalised states) order-5/6 elements on
two-particle states, default jets. Purpose: identify the eps^6 processes that connect P4 states to the
order-4-penalised states I (gap 3 at q=1, gap 4 at q=3), and test whether the eps^8 label exchange is
the second-order process  -K6(B<-I) K6(I<-A) / Pi_I  routed through I."""
import numpy as np, sys, json
from tools import *
L = int(sys.argv[1]) if len(sys.argv) > 1 else 14
out = {}
for q in (1, 3):
    J = base_jets(q)
    u6, t6, c6 = (50., -24., 2.) if q == 1 else (332/3, -80., 18.)
    J = merge(J, {6: dict(u=u6, t=t6, s=-c6)})
    o = hierarchy(L, J, 3)
    o = hierarchy(L, J, 6, P4_override=o['P2'])   # K only; F unused
    P2 = o['P2']; idx = words_index(P2)
    K5 = dense(o['K'][5]); K6 = dense(o['K'][6]); K4 = dense(o['K'][4])
    def occ(w): return tuple(int(s) for s in range(L) if (int(w) >> s) & 1)
    res = {}
    for g in (3, 4, 5, 6, 7):
        i = idx[two_particle(L, 0, g)]
        res[g] = {'K4diag': round(K4[i, i].real, 8),
                  'K5': {str(occ(P2[j])): complex(np.round(K5[i, j], 6)) for j in np.flatnonzero(np.abs(K5[i]) > 1e-9)},
                  'K6_N2': {str(occ(P2[j])): complex(np.round(K6[j, i], 6)) for j in np.flatnonzero(np.abs(K6[:, i]) > 1e-9)
                            if bin(int(P2[j])).count('1') == 2}}
        print('q', q, 'gap', g, 'K4diag', res[g]['K4diag'])
        print('   K5 nonzero:', res[g]['K5'])
        print('   K6 -> two-particle:', res[g]['K6_N2'])
    out[q] = res
json.dump({str(k): v for k, v in out.items()}, open('k6route_L%d.json' % L, 'w'), indent=1, default=str)
