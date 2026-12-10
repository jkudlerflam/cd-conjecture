"""For each conserved marker family with dynamics (markers_L8.json), list the single
'word moves' |u><v|+h.c. on 3 consecutive qubits whose translation sum commutes with every marker.
Exact check on rings L=8 and 9 over all basis states."""
import itertools, json
import numpy as np

def check(L, W, k, u, v):
    N = 2 ** L; st = np.arange(N); bits = (st[:, None] >> np.arange(L)) & 1
    P = np.zeros(N, bool)
    for w in W:
        m = np.ones(N, bool)
        for t in range(k): m &= bits[:, t] == w[t]
        P |= m
    # H = sum_i |u><v|_i + h.c. ; commutes with P0 iff for every nonzero element P equal on both ends
    for i in range(L):
        idx = [(i + t) % L for t in range(3)]
        for a, b in ((u, v), (v, u)):
            m = np.ones(N, bool)
            for t in range(3): m &= bits[:, idx[t]] == b[t]
            src = st[m]
            dst = src.copy()
            for t in range(3):
                dst = (dst & ~(1 << idx[t])) | (a[t] << idx[t])
            if np.any(P[src] != P[dst]): return False
    return True

data = json.load(open('markers_L8.json'))['offdiag_rank_by_marker_wordset']
words = list(itertools.product((0, 1), repeat=3))
res = {}
for name, r in data.items():
    if not r: continue
    W = [tuple(int(c) for c in w) for w in name.split(',')]
    k = len(W[0])
    mv = [f"{''.join(map(str,u))}<->{''.join(map(str,v))}" for u, v in itertools.combinations(words, 2)
          if check(8, W, k, u, v) and check(9, W, k, u, v)]
    res[name] = mv
    print(name, mv)
json.dump(res, open('marker_moves.json', 'w'), indent=1)
