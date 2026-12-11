"""[proved-check] With J = 0 the bond conserves the reduced flavour word (free product Z2*Z2*Z2): open chain L=7,
H matrix elements only connect configurations with the same reduced word.  Also counts sectors."""
import numpy as np, itertools
from tfv import bond
def red(cfg):
    st = []
    for s in cfg:
        if s == 0: continue
        if st and st[-1] == s: st.pop()
        else: st.append(s)
    return tuple(st)
for J in (0.0, 0.3):
    h = bond(0.2, 1.7, J=J); L = 7; d = 4
    T = h.reshape(d, d, d, d)
    bad = 0; words = set()
    for cfg in itertools.product(range(d), repeat=L):
        w = red(cfg); words.add(w)
        for j in range(L - 1):
            a, b = cfg[j], cfg[j + 1]
            for a2 in range(d):
                for b2 in range(d):
                    if abs(T[a2, b2, a, b]) > 1e-12:
                        c2 = list(cfg); c2[j] = a2; c2[j + 1] = b2
                        if red(c2) != w: bad += 1
    print(f'J={J}: transitions changing the reduced word: {bad}; distinct words at L={L}: {len(words)}')
