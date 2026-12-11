"""Priority 4/5: independent small N-particle ED of the eps^6 model (pairwise nearest-gap potentials V(g) and
constrained hops by +-m read off the microscopic h6 table from twobody_ind.py) + exchange J on gap-5 pairs,
with an optional contact detuning s (V5,V7 moved toward the like value as in manybody s-scan; settable at eps^6 by
range-6/8 diagonal jets).  Reports the lowest energy per residue composition (N_0..N_{m-1}) up to permutations."""
import sys, json, itertools, numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

q = int(sys.argv[1]); L = int(sys.argv[2]); N = int(sys.argv[3]); J = float(sys.argv[4]); s = float(sys.argv[5])
rho = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
m = 4 if q == 1 else 3; t = 1.0 if q == 1 else 128/3
d = json.load(open(f'h6_q{q}_L{16 if q == 1 else 18}.json'))
two = {tuple(int(x) for x in k.strip('()').split(',')): v / t for k, v in d['two'].items()}
V = {g: two.get((g, 0, 0), 0.) for g in range(1, 12)}
if q == 1:
    V[5] += s * (-2 - V[5]); V[7] += s * (-2 - V[7])     # toward like contact V(4)=-2
else:
    V[5] += s * (-2 - V[5]); V[7] += s * (-2 - V[7]); V[8] *= (1 - s)
allowed = (lambda g: g >= 4) if q == 1 else (lambda g: g == 3 or g >= 5)
print('V', {g: round(v, 4) for g, v in V.items() if abs(v) > 1e-12})
states = [c for c in itertools.combinations(range(L), N)
          if all(allowed((c[(i + 1) % N] - c[i]) % L) for i in range(N))]
idx = {c: i for i, c in enumerate(states)}
def gaps(c): return [(c[(i + 1) % N] - c[i]) % L for i in range(N)]
R, C, X = [], [], []
def add(i, c2, a):
    c2 = tuple(sorted(x % L for x in c2))
    if c2 in idx: R.append(idx[c2]); C.append(i); X.append(a)
for c, i in idx.items():
    g = gaps(c)
    R.append(i); C.append(i); X.append(sum(V.get(x, 0.) for x in g))
    for k in range(N):
        for dd in (m, -m):
            c2 = list(c); c2[k] += dd; add(i, c2, -1.0)
    for k in range(N):          # exchange on adjacent pair (c[k], c[k+1]) with gap 5 (forward) and h.c.
        if g[k] == 5:
            x, y = c[k], c[k] + 5
            moves = [((x + 1, y + 3), -J), ((x - 3, y - 1), -J)] if q == 1 else \
                    [((x + 2, y + 4), -J), ((x - 4, y - 2), -J), ((x - 1, y + 1), -rho * J)]
            for (nx, ny), a in moves:
                c2 = [z for j, z in enumerate(c) if j not in (k, (k + 1) % N)] + [nx, ny]
                c2 = tuple(sorted(z % L for z in c2))
                if c2 in idx and len(set(c2)) == N:
                    R += [idx[c2], i]; C += [i, idx[c2]]; X += [a, a]
H = sparse.csr_matrix((X, (R, C)), shape=(len(states),) * 2)
assert abs(H - H.T).max() < 1e-12
comp = np.array([tuple(np.bincount([x % m for x in c], minlength=m)) for c in states])
res = {}
for key in sorted(set(map(tuple, comp))):
    sel = np.flatnonzero((comp == key).all(axis=1))
    Hs = H[sel][:, sel]
    e = np.linalg.eigvalsh(Hs.toarray())[0] if len(sel) < 1500 else eigsh(Hs, k=1, which='SA')[0][0]
    res[str(key)] = float(e)
best = sorted(res.items(), key=lambda kv: kv[1])
print(f'q={q} L={L} N={N} J={J} s={s} rho={rho} dim={len(states)}')
for k, e in best[:8]: print('  ', k, round(e, 5))
