"""Period-2 (sublattice-resolved) abelian invariants of a class structure; rank of label vectors (labels placed at
even start); smallest nonneg integer relations among labels (up to total 6 objects)."""
import sys, itertools, numpy as np
classes = [c.split(',') for c in sys.argv[1].split(';')]; words = sys.argv[2].split(',')
rel = []
for cl in classes:
    for a, b in zip(cl, cl[1:]):
        for par in (0, 1):
            v = [0]*8
            for w, sg in ((a, 1), (b, -1)):
                v[int(w[0])*2 + par] += sg; v[int(w[1])*2 + (1-par)] += sg
            rel.append(v)
R = np.array(rel, float)
u, sv, Vt = np.linalg.svd(R); r = (sv > 1e-9).sum(); F = Vt[r:]
def vec(w):
    v = np.zeros(8)
    for i, c in enumerate(w): v[int(c)*2 + (i % 2)] += 1
    return v
X = np.array([F @ (vec(w) - vec('0'*len(w))) for w in words]).T
print('period-2 invariants', F.shape[0], ' label rank', np.linalg.matrix_rank(X, 1e-9), 'of', len(words))
n = len(words); found = []
for tot in range(2, 8):
    for a in itertools.product(range(tot+1), repeat=n):
        for b in itertools.product(range(tot+1), repeat=n):
            if sum(a)+sum(b) != tot or any(x and y for x, y in zip(a, b)) or a >= b or not any(b) or not any(a): continue
            if np.abs(X @ (np.array(a) - np.array(b))).max() < 1e-9: found.append((a, b))
    if found: print('smallest relations (total objects', tot, '):', found[:6]); break
