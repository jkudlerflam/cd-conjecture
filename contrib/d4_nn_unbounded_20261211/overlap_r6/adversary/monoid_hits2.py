"""Independent Krylov check of construction hits with labels of any length (rep arrays + label words as data).
Literal bond = generic random amplitudes inside each class; BFS components; OBC and PBC.
For L in a range: all multisets of <= kmax labels that fit; every ordering (contiguous, then 0-padded).
Reports passing failures and protection failures (two different contents in one component).
Also prints the abelianised invariant rank of the label content vectors (necessary-condition diagnostic).
usage: python monoid_hits2.py '<rep list>' 'w1,w2,...' Lmin Lmax [kmax]"""
import sys, itertools, numpy as np
sys.path.insert(0, '.')
from adv6 import reach
rng = np.random.default_rng(7)
rep = eval(sys.argv[1]); words = [[int(c) for c in w] for w in sys.argv[2].split(',')]
Lmin, Lmax = int(sys.argv[3]), int(sys.argv[4]); kmax = int(sys.argv[5]) if len(sys.argv) > 5 else 3
h = np.zeros((16, 16)); cls = {}
for p, r in enumerate(rep): cls.setdefault(r, []).append(p)
for r, mem in cls.items():
    for a, b in itertools.combinations(mem, 2):
        v = rng.uniform(0.5, 1.5); h[a, b] = h[b, a] = -v
print('classes', [[f'{p//4}{p%4}' for p in v] for v in cls.values() if len(v) > 1])
print('labels', sys.argv[2])
# abelian invariants
rel = []
for mem in cls.values():
    for a, b in zip(mem, mem[1:]):
        v = np.zeros(4); v[a//4] += 1; v[a%4] += 1; v[b//4] -= 1; v[b%4] -= 1
        if v.any(): rel.append(v)
if rel:
    _, sv, Vt = np.linalg.svd(np.array(rel)); r = (sv > 1e-9).sum(); inv = Vt[r:]
else: inv = np.eye(4)
cont = np.array([[w.count(a) for a in range(4)] for w in words])
# remove vacuum (letter 0) count: fixed L makes n0 dependent; project to n1..n3 combos orthogonal? use full then subtract L-dependence
X = cont @ inv.T
tot = np.ones(4) @ inv.T  # invariant value of one extra letter... (vacuum padding changes n0)
vac = np.eye(4)[0] @ inv.T
# content of a configuration = sum labels + (L - sum len) vacuum; subtract vacuum per letter: X - len*vac
Xr = X - np.array([len(w) for w in words])[:, None] * vac[None, :]
print('abelian invariants dim', inv.shape[0], ' label-content rank (vacuum-relative):', np.linalg.matrix_rank(Xr, 1e-9), 'of', len(words))
def idx(wd): return int(sum(c*4**(len(wd)-1-i) for i, c in enumerate(wd)))
for pbc in (False, True):
    for L in range(Lmin, Lmax+1):
        res = {}
        for k in range(0, kmax+1):
            for combo in itertools.combinations_with_replacement(range(len(words)), k):
                if sum(len(words[i]) for i in combo) > L: continue
                res[combo] = {idx(sum((words[i] for i in perm), []) + [0]*(L - sum(len(words[i]) for i in perm)))
                              for perm in set(itertools.permutations(combo))}
        comp = {}; nc = 0; big = []
        for combo, seeds in res.items():
            for sd in seeds:
                if sd in comp: continue
                try: R = set(reach([sd], h, 4, L, pbc, maxn=4_000_000).tolist())
                except RuntimeError: comp[sd] = ('big', sd); big.append(combo); continue
                for s2 in res.values():
                    for y in s2:
                        if y in R: comp[y] = nc
                nc += 1
        nonpass = [c for c, s in res.items() if len({comp[x] for x in s}) > 1]
        inv_ = {}
        for c, s in res.items():
            for x in s: inv_.setdefault(comp[x], set()).add(c)
        merged = [sorted(v) for v in inv_.values() if len(v) > 1]
        print(f"  {'PBC' if pbc else 'OBC'} L={L}: contents {len(res)} nonpass {nonpass[:3]} merged {merged[:4]} big {big[:2]}", flush=True)
