"""Check the local commutations, the truncated walk and the second rotation."""
from itertools import product

import numpy as np
from check import moves, WALK
from model import ABC, green


def labels(x):
    return tuple(((x+x)[i:i+3] in ('1CC', 'CC0', 'CCC'), (x+x)[i:i+2] == 'CC')
                 for i in range(len(x)))


def local():
    count = 0
    for w in product(ABC, repeat=7):
        x = ''.join(w)
        if x[1:5] == 'CC10' and x[5] != 'C':
            assert labels(x) == labels(x[:4]+'C'+x[5:])
            count += 1
        if x[2] != 'C' and x[5] != 'C' and x[3] == 'C' and x[4] != 'C':
            y = x[:3]+x[4]+x[3]+x[5:]
            assert labels(x) == labels(y) and y in moves(x, WALK, False)
            count += 1
    print('local commutations', count)


def returns():
    count = 0
    for m in range(1, 8):
        for word in product('01', repeat=m-1):
            x = ''.join(word)
            A = np.eye(m, 1)
            J = np.zeros((m, m))
            states = ['CC1'+x[:j]+'C'+x[j:]+'0' for j in range(m)]
            for j, y in enumerate(states):
                for z, v in moves(y, WALK).items():
                    J[states.index(z), j] = v
            for a in [3., 2.+1/m**2]:
                K = a*np.eye(m)+J
                value = (A.T@np.linalg.solve(K, A)).item()
                assert np.isclose(value, green(m, a), atol=1e-13, rtol=0)
                # Medium rotation on the neutral site + one reached walk.
                high = np.zeros((m+1, m+1))
                high[1:, 1:] = K
                V = np.zeros_like(high)
                V[1, 0] = V[0, 1] = 1.
                G = np.zeros_like(A)
                for r in range(15):
                    G = (A-J@G)/a
                    S = np.zeros_like(high)
                    S[1:, :1], S[:1, 1:] = G, -G.T
                    D = S@high-high@S
                    second = S@V-V@S+(S@D-D@S)/2
                    res = (2/a)**(r+1)
                    assert np.linalg.norm((V+D)[:, 0], 1) <= res+1e-13
                    assert abs(second[0, 0]+value) <= 2*res/(a-2)+1e-13
                    count += 1
    print('truncated rotations', count)


if __name__ == '__main__':
    local()
    returns()
