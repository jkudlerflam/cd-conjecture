"""All-N check on rings with m | L: for each effective order, count N-conserving matrix elements that keep
every residue number N_a but change the cyclic residue word (= label exchange, any particle number),
and elements that change the N_a (one-body-like residue change), by particle number."""
import sys, json
import numpy as np
from micro import default_jets, add_jets
from effective import heff
from jets import admissible

def word(s, L, m):
    w = tuple(j % m for j in range(L) if s >> j & 1)
    return min(w[i:]+w[:i] for i in range(len(w))) if w else ()

def counts(s, L, m):
    c = [0]*m
    for j in range(L):
        if s >> j & 1: c[j % m] += 1
    return tuple(c)

q = int(sys.argv[1]); L = int(sys.argv[2]); m = 4 if q == 1 else 3
assert L % m == 0
cases = [('default', None), ('alpha=1', {3: {'p': 1.0}}), ('alpha=0.3i', {3: {'p': 0.3j}})]
rng = np.random.default_rng(7)
ex = {}
for k in (3, 4, 5, 6, 7):
    ex[k] = {key: 0.1*(rng.normal()+(1j*rng.normal() if key != 'v' else 0)) for key in 'vpab'}
cases.append(('random_jets_3to7_fit6', ex))
out = {}
for name, extra in cases:
    if extra is None:
        J = default_jets(q)
    else:
        J, rep = admissible(L, q, extra, fit6=True); assert rep['ok'], rep
    w, h, A, B, info = heff(L, J, 8, check_quadratic=False)
    nn = np.array([bin(int(s)).count('1') for s in w])
    W = [word(int(s), L, m) for s in w]; C = [counts(int(s), L, m) for s in w]
    res = {}
    for j, M in enumerate(h):
        r = {}
        rows, cols = np.nonzero(np.abs(M) > 1e-8)
        for a, b in zip(rows, cols):
            if a == b or nn[a] != nn[b]: continue
            if C[a] == C[b] and W[a] != W[b]: key = f'N{nn[a]}_word_exchange'
            elif C[a] != C[b]: key = f'N{nn[a]}_Na_changing'
            else: continue
            r[key] = r.get(key, 0) + 1
        res[6+j] = r
    out[name] = res
    print(name, res, flush=True)
json.dump(out, open(f'wordcheck_q{q}_L{L}.json', 'w'), indent=1)
