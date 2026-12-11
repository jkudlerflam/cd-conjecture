"""[numerical] Level-K one-particle elements (on P2, before eliminating penalised gaps) for several pair amplitudes p
(alpha=1, beta=-1).  Tests that the order-5 creation {x}->{x,x+g} (g=3,4) and the order-6 one-body hop by g are
proportional to the order-4 penalty Pi_g (dressed-projector structure Pi_g |chi_g><chi_g|)."""
import numpy as np, json
from tools import *
L = 14
rows = []
for p in (1.0, 3.0, 1.5, 2.0, 0.5+0.5j):
    # refit order-4 one-body so that the single particle has no order-4 dispersion
    Jf, o4, rep = run(L, 1, {2: dict(p=p-1)}, order=4, P4_override=hierarchy(L, merge(base_jets(1), {2: dict(p=p-1)}), 3)['P2'])
    o6 = hierarchy(L, Jf, 6, P4_override=o4['P2'])
    P2 = o6['P2']; idx = words_index(P2); K4, K5, K6 = (dense(o6['K'][k]) for k in (4, 5, 6))
    one = idx[1]
    Pi3 = K4[idx[two_particle(L, 0, 3)], idx[two_particle(L, 0, 3)]].real
    Pi4 = K4[idx[two_particle(L, 0, 4)], idx[two_particle(L, 0, 4)]].real
    r = dict(p=str(p), Pi3=Pi3, Pi4=Pi4,
             K5_create3=complex(K5[idx[two_particle(L, 0, 3)], one]), K5_create4=complex(K5[idx[two_particle(L, 0, 4)], one]),
             K5_create5=complex(K5[idx[two_particle(L, 0, 5)], one]),
             K6_hop={r_: complex(np.round(K6[idx[1 << r_], one], 8)) for r_ in range(1, 7)})
    rows.append(r); print(r)
json.dump(rows, open('dressed_L14.json', 'w'), indent=1, default=str)
