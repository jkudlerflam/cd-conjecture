"""Independent Krylov check of construction/monoid_search hits (rep arrays used as data only).
Generic random amplitudes inside each class of two-site configurations -> literal 16x16 bond; components by BFS/csgraph.
Tests: (1) single labels u0^k distinct for all k (OBC and PBC); (2) all multisets of <=3 labels at L up to 12:
same content -> same class (passing), different content -> different class (protection)."""
import sys, itertools, numpy as np
sys.path.insert(0, '.')
from adv6 import *
rng = np.random.default_rng(1)
HITS = [([0, 1, 2, 3, 1, 5, 6, 7, 8, 6, 10, 1, 12, 7, 1, 15], [6, 7, 26, 31]),
        ([0, 1, 2, 3, 4, 5, 3, 7, 8, 9, 10, 11, 9, 7, 11, 15], [7, 31, 47, 63])]
def bond(rep):
    h = np.zeros((16, 16))
    cls = {}
    for p, r in enumerate(rep): cls.setdefault(r, []).append(p)
    for r, mem in cls.items():
        for a, b in itertools.combinations(mem, 2):
            v = rng.uniform(0.5, 1.5); h[a, b] = h[b, a] = -v
    return h, cls
def w3(x): return [x // 16, (x // 4) % 4, x % 4]
def idx_of(word): return int(sum(c*4**(len(word)-1-i) for i, c in enumerate(word)))
for rep, S in HITS:
    h, cls = bond(rep)
    print('rep', rep, 'classes', {k: [f'{p//4}{p%4}' for p in v] for k, v in cls.items() if len(v) > 1})
    words = [w3(x) for x in S]; print('labels', [''.join(map(str, w)) for w in words])
    for pbc in (False, True):
        for L in range(5, 13):
            res = {}
            for k in range(0, 4):
                for combo in itertools.combinations_with_replacement(range(len(S)), k):
                    if 3*k > L: continue
                    # all orderings, placed contiguously then padded
                    cl = set()
                    for perm in set(itertools.permutations(combo)):
                        wd = sum((words[i] for i in perm), []) + [0]*(L-3*k)
                        cl.add(idx_of(wd))
                    res[combo] = cl
            # compute classes via BFS of each seed (cache)
            rep_of = {}
            comp_id = {}
            ncomp = 0
            bad = []
            for combo, seeds in res.items():
                ids = set()
                for sd in seeds:
                    if sd in comp_id: ids.add(comp_id[sd]); continue
                    try:
                        R = reach([sd], h, 4, L, pbc, maxn=3_000_000)
                    except RuntimeError:
                        ids.add(('big', sd)); continue
                    for x in res.values():
                        for y in x:
                            if y in set() : pass
                    Rs = set(R.tolist())
                    for c2, s2 in res.items():
                        for y in s2:
                            if y in Rs: comp_id[y] = ncomp
                    ids.add(ncomp); ncomp += 1
                rep_of[combo] = ids
            nonpass = [c for c, ids in rep_of.items() if len(ids) > 1]
            # protection: distinct combos must not share a component
            inv = {}
            for c, ids in rep_of.items():
                for i in ids: inv.setdefault(i, set()).add(c)
            merged = [sorted(v) for v in inv.values() if len(v) > 1]
            print(f"  {'PBC' if pbc else 'OBC'} L={L}: contents {len(res)}, not-passing {nonpass[:4]}{'...' if len(nonpass)>4 else ''}, merged {merged[:4]}{'...' if len(merged)>4 else ''}", flush=True)
