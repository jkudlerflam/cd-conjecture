"""verify_hits.py — triple-level protection test for search hits (monoid_search.py).
For each hit (structure rep, label set S of padded length-3 words) build length-10 Krylov classes and check that
all multisets of <= 3 labels (concatenated, padded with vacuum 0 to length 10) lie in distinct classes, and that
the abelian (letter-count) invariants of the structure separate them.  Prints the colliding multisets."""
import sys, json, glob, itertools
import numpy as np
from monoid_search import classes

def word(x, L=3): return ''.join(str((x >> (2 * (L - 1 - i))) & 3) for i in range(L))

def verify(rep, S, L=10):
    R = classes(np.array(rep, np.int64), L)
    seen = {}
    bad = []
    for k in range(4):
        for ms in itertools.combinations_with_replacement(S, k):
            x = 0
            for u in ms: x = x * 64 + u
            x = x * 4 ** (L - 3 * k)
            c = R[x]
            if c in seen: bad.append((seen[c], ms))
            else: seen[c] = ms
    return bad

if __name__ == '__main__':
    for f in sorted(glob.glob(sys.argv[1] if len(sys.argv) > 1 else 'data_search_*.json')):
        d = json.load(open(f))
        for h in d['hits']:
            S = [x for x in h['S'] if x]
            rep = h['rep']; cl = {}
            for p, r in enumerate(rep): cl.setdefault(r, []).append(word(p, 2))
            bad = verify(rep, S)
            print(f, [v for v in cl.values() if len(v) > 1], [word(x) for x in S], 'collisions', len(bad),
                  [([word(u) for u in a], [word(u) for u in b]) for a, b in bad[:3]])
