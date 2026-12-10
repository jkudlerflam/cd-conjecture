"""Second order in the number-changing order-7 coefficient (default jets).
M2(E) = h7_{2,1} (E-h6_1)^{-1} h7_{1,2} + h7_{2,3} (E-h6_3)^{-1} h7_{3,2},  h6 shifted by (Delta+2t) N so
one particle costs Delta at its band bottom; E = 2 Delta - 4t (two-particle threshold).  Only for
Delta > 6t are the N=1 and N=3 channels closed at E (for Delta <= 6t one of them is open: real
number-changing processes, no static two-body reduction exists).  Exchange-class elements of M2
contribute at eps^8 next to the direct h8 exchange (-t)."""
import sys, json
import numpy as np
from fractions import Fraction
from micro import default_jets
from effective import heff
from classify import table, kind

q = int(sys.argv[1]); L = int(sys.argv[2]); m = 4 if q == 1 else 3
w, h, A, B, info = heff(L, default_jets(q), 7, check_quadratic=False)
h6, h7 = h[0], h[1]
nn = np.array([bin(int(s)).count('1') for s in w])
pos = {int(s): i for i, s in enumerate(w)}
t = -h6[pos[1 << m], pos[1]].real
I = {n: np.flatnonzero(nn == n) for n in (1, 2, 3)}
blk = lambda M, a, b: M[np.ix_(I[a], I[b])]
# large-Delta numerator  (G1 ~ +1/Delta, G3 ~ -1/Delta)
num = blk(h7, 2, 1) @ blk(h7, 1, 2) - blk(h7, 2, 3) @ blk(h7, 3, 2)
w2 = w[I[2]]


def ex_table(M):
    T = table(w2, M, L)
    return {k: complex(np.mean(a)) for k, a in T.items() if kind(k, m) == 'two_body_exchange'}


out = {'q': q, 'L': L, 't': t}
exn = ex_table(num)
out['numerator_exchange'] = {str(k): [v.real, v.imag] for k, v in sorted(exn.items())}
print('t', t, 'large-Delta numerator (coefficient of 1/Delta), exchange class:')
for k, v in sorted(exn.items()):
    print('   ', k, str(Fraction(v.real).limit_denominator(5000)))
rows = []
for Delta_t in (7, 10, 20, 40, 80):
    Delta = Delta_t*t
    c = Delta + 2*t
    E = 2*Delta - 4*t
    G1 = np.linalg.inv(E*np.eye(len(I[1])) - (blk(h6, 1, 1) + c*np.eye(len(I[1]))))
    G3 = np.linalg.inv(E*np.eye(len(I[3])) - (blk(h6, 3, 3) + 3*c*np.eye(len(I[3]))))
    M2 = blk(h7, 2, 1) @ G1 @ blk(h7, 1, 2) + blk(h7, 2, 3) @ G3 @ blk(h7, 3, 2)
    ex = ex_table(M2)
    key = (5, 1, 3) if q == 1 else (5, 2, 4)
    val = ex.get(key, 0)
    rows.append(dict(Delta_over_t=Delta_t, key=list(key), M2_exchange=[complex(val).real, complex(val).imag],
                     M2_times_Delta=complex(val*Delta).real, direct_h8=-t,
                     n_exchange_elements=len(ex)))
    print(f'Delta={Delta_t}t: M2[{key}]={complex(val).real:.6g}  (x Delta = {complex(val*Delta).real:.6g});  direct h8 = {-t:.6g};  #exchange classes {len(ex)}')
out['rows'] = rows
json.dump(out, open(f'k7second_q{q}_L{L}.json', 'w'), indent=1)
