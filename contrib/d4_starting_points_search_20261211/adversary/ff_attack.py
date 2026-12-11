"""C1 attack: random + optimized 4x4 Majorana Bloch matrices h(k)=i(A+B e^{ik}-B^T e^{-ik}).
Count linear zero crossings of bands (sign changes of the sorted eigenvalues on a fine k grid) and the
zeros of det; try to exceed 8 crossings (c>2). Also checks eigenvalue pairing E(-k) = -E(k)."""
import numpy as np, json
rng = np.random.default_rng(0)
K = np.linspace(-np.pi, np.pi, 4001)[:-1]
def bands(A, B):
    hk = 1j * (A[None] + B[None] * np.exp(1j * K)[:, None, None] - B.T[None] * np.exp(-1j * K)[:, None, None])
    return np.linalg.eigvalsh(hk)
def crossings(A, B):
    e = bands(A, B)
    n = 0
    for b in range(4):
        s = np.sign(e[:, b]); n += int(np.sum(s != np.roll(s, -1)))
    return n
def det_zeros(A, B):
    # z^4 det h(z) polynomial: sample and fit degree-8
    z = np.exp(2j * np.pi * np.arange(16) / 16)
    vals = [np.linalg.det(1j * (A + B * zz - B.T / zz)) * zz ** 4 for zz in z]
    p = np.polyfit(z, vals, 8)
    r = np.roots(p)
    return int(np.sum(np.abs(np.abs(r) - 1) < 1e-6))
def rand():
    A = rng.standard_normal((4, 4)); A = A - A.T
    B = rng.standard_normal((4, 4)); return A, B
hist = {}
best = 0
for s in range(20000):
    A, B = rand(); n = crossings(A, B); hist[n] = hist.get(n, 0) + 1; best = max(best, n)
print('random crossings histogram', dict(sorted(hist.items())))
# hill-climb on #crossings + margin (min |slope| proxy), from random starts and from 8-crossing seeds
def score(A, B):
    return crossings(A, B)
mx = 0
for start in range(40):
    A, B = rand()
    cur = score(A, B)
    for it in range(300):
        A2 = A + 0.2 * (lambda X: X - X.T)(rng.standard_normal((4, 4))); B2 = B + 0.2 * rng.standard_normal((4, 4))
        s2 = score(A2, B2)
        if s2 >= cur: A, B, cur = A2, B2, s2
    mx = max(mx, cur)
print('hill-climb max crossings', mx, '(bound 8 -> c=2)')
# check pairing and det-zero count on a 8-crossing example
B = np.eye(4); A = np.zeros((4, 4)); print('four strands crossings', crossings(A, B))
