"""Reference: su(m) XX chain H = -sum_i sum_{a!=b} |b a><a b|_{i,i+1} (unlike-only transpositions, ring)
vs SU(m) Heisenberg (all transpositions incl. like = identity) -- ground energy per composition."""
import itertools, numpy as np, sys, json
from scipy import sparse
from scipy.sparse.linalg import eigsh
def words(comp):
    m = len(comp); N = sum(comp)
    base = sum(([a]*c for a, c in enumerate(comp)), [])
    return sorted(set(itertools.permutations(base)))
def e0(comp, sign=-1, k=2):
    W = words(comp); idx = {w: i for i, w in enumerate(W)}; N = sum(comp)
    R, C, V = [], [], []
    for i, w in enumerate(W):
        for j in range(N):
            a, b = w[j], w[(j+1) % N]
            if a == b: continue
            v = list(w); v[j], v[(j+1) % N] = b, a
            R.append(idx[tuple(v)]); C.append(i); V.append(sign)
    H = sparse.coo_matrix((V, (R, C)), shape=(len(W),)*2).tocsr()
    n = len(W)
    ev = np.linalg.eigvalsh(H.toarray()) if n < 2000 else np.sort(eigsh(H, k=k, which='SA')[0])
    return [float(x) for x in ev[:k]], n
out = {}
for N in [6, 9, 12]:
    for comp in [(N//3,)*3 if N % 3 == 0 else None, (N//3-1, N//3, N//3+1), (0, N//2, N - N//2), (0, 0, N)]:
        if comp is None: continue
        for sgn in [-1, 1]:
            e, n = e0(comp, sgn)
            out[f'{N}_{comp}_{sgn}'] = e
            print(N, comp, 'sign', sgn, 'dim', n, 'E0/N', round(e[0]/N, 5), 'E0', round(e[0], 5), flush=True)
json.dump(out, open('xxm.json', 'w'))
