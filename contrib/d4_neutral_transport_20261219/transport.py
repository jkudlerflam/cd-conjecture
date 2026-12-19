"""Check the three allowed XY labels using the physical ququart bond."""

from collections import Counter

import numpy as np


def check(a, b):
    assert np.max(np.abs(a - b)) < 2.e-11


r = np.sqrt(2.)
letters = np.eye(4)
X, Y = letters[:2], letters[2:]
xx, xy, yy, yx = [np.kron(a, b) for a, b in
                  ((X, X), (X, Y), (Y, Y), (Y, X))]
N, Q, wall = (xy[0]+xy[3])/r, (xy[0]-xy[3])/r, (yx[0]+yx[3])/r
labels = np.array([N, xy[1], xy[2]])
H = np.array([[1., 1.], [1., -1.]])/r
D = -2*H
V = np.zeros((16, 16))
for i in range(2):
    for j in range(2):
        V -= D[1-i, j]*np.outer(xx[2*i+j], labels[1+i])
        V += D[i, j]/r*np.outer(N, yy[2*i+j])
high = np.outer(Q, Q) + yx.T@yx - np.outer(wall, wall)
mass = labels[1:].T@labels[1:]
bond = 53*high + .73*yx.T@yx + 3*mass + V + V.T
pairs = np.count_nonzero(np.triu(bond, 1))
diagonal = np.count_nonzero(np.diag(bond))
assert (pairs, diagonal) == (14, 8)
print('reversible pairs, diagonal positions', pairs, diagonal)
for a, b in ((X, Y), (Y, X)):
    basis = np.kron(np.kron(a, b), a)
    tests = np.kron(high, np.eye(4)) + np.kron(np.eye(4), high)
    gap = np.linalg.eigvalsh(basis@tests@basis.T)[0]
    check(gap, 1-np.sqrt(3.)/2)
    print('singleton minimum', round(gap, 10))

steps = np.kron(bond, np.eye(4)) + np.kron(np.eye(4), bond)
T = np.kron(X, labels)@steps@np.kron(labels, Y).T
ref = np.zeros_like(T)
ref[::3, :2] = -H
for s in range(2):
    for x in range(2):
        ref[3*s+2-x, 2+2*s+x] = -D[1-s, 1-x]
check(T, ref)
check(T.T@T, np.diag([1., 1., 2., 2., 2., 2.]))
print('column Gram', np.round(T.T@T, 8).diagonal())

for n in range(7):
    sizes = Counter()
    for d, row, col, w in ((1, [0, 3], [0, 1], 1.),
                           (2, [1, 2, 4, 5], [2, 3, 4, 5], r)):
        step = T[np.ix_(row, col)]
        count = d*(2**n)
        gauge = np.eye(count)
        # After conjugation the entire path is a scalar tridiagonal.
        edges = np.zeros((n+1, n+1))
        for j in range(n):
            hop = np.kron(np.kron(np.eye(2**j), step), np.eye(2**(n-1-j)))
            nxt = -hop@gauge/w
            check(nxt.T@nxt, np.eye(count))
            check(nxt.T@hop@gauge, -w*np.eye(count))
            gauge = nxt
            edges[j, j+1] = edges[j+1, j] = -w
        eig = np.linalg.eigvalsh(edges)
        check(eig, -2*w*np.cos(np.pi*np.arange(1, n+2)/(n+2)))
        sizes[d] = count
    print('bits', n, 'orbital multiplicities', sizes[1], sizes[2])

f = lambda j: 2*np.cos(np.pi/(j+2))
k = np.arange(513)
for n in range(2, 129):
    s = (f(n+1)-f(n-1))/2
    margin = (2*f(n)-f(n+1)-f(n-1))/2
    price = f(n)-(n+4)*s
    loss = price - f(k) + (k+4)*s
    assert 0 < margin < s
    assert np.all(loss >= margin*np.abs(k-n)-1.e-12)
    assert np.argmin(loss) == n
print('spacing checked at n=2..128 against k=0..512')
