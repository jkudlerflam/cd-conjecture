"""Mirror-free Gram check on an effective two-head return. NumPy and SciPy."""
from math import comb

import numpy as np
from scipy.linalg import solve_continuous_lyapunov
from scipy.sparse import csc_matrix, eye, kron
from scipy.sparse.linalg import splu


def path(n):
    a = 4*np.eye(n+1)-np.eye(n+1, k=1)-np.eye(n+1, k=-1)
    a[0, 0] += 1
    return a


def gram(n):
    # Evolve a source at n, insert first the 0 projector, then i.
    # Output at n is the inverse transform of G[n,i] G[i,0] G[0,n].
    l = n+1
    b = np.kron(np.eye(n+2), path(n))
    b[l, 0] = -1
    for i in range(n):
        b[(i+2)*l+i, l+i] = -1
    q = np.zeros_like(b)
    q[n, n] = 1
    full = solve_continuous_lyapunov(b, q)
    out = np.arange(2, n+2)*l+n
    return full[np.ix_(out, out)]


def literal(n, g=None, all_species=False):
    """Construct signed walks and Pauli flips in the original tape basis."""
    d = 2**n
    h = 2*(n+1)*d

    def entry(j, s, word):
        return (2*j+s)*d+word

    def tape(left):
        k = np.kron(path(n), np.eye(2*d)).astype(complex)
        v = np.zeros_like(k)
        for x in range(d):
            for j in range(n):
                a, b = entry(j, 0, x), entry(j+1, 0, x)
                if (x >> j) & 1:
                    k[a, b] = k[b, a] = 1
                c = entry(j, 1, x ^ (1 << j))
                v[a, c] = v[c, a] = 1
            far = 0 if left else n
            u, w = entry(far, 0, x), entry(far, 1, x)
            v[u, w] = 1 if left else -1j
            v[w, u] = v[u, w].conjugate()
        return csc_matrix(k), csc_matrix(v)

    kl, vl = tape(True)
    kr, vr = tape(False)
    base = kron(kl, eye(h))+kron(eye(h), kr)
    v = (kron(vl, eye(h))+kron(eye(h), vr)).tocsr()
    solve = splu((base if g is None else base+g*v).tocsc()).solve
    count = 6 if g is None else 1
    if all_species:
        assert g is not None
        starts = [entry(n, s, x)*h+entry(0, t, y)
                  for s in (0, 1) for t in (0, 1) for x in range(d) for y in range(d)]
        inject = np.zeros((h*h, 4*d*d), complex)
        inject[starts] = np.eye(4*d*d)
        return -solve(inject)[starts].reshape(4, d*d, 4, d*d)
    orders = np.zeros((count, d*d, d*d), complex)
    for s in [0, 1]:
        starts = [entry(n, s, x)*h+entry(0, s, y) for x in range(d) for y in range(d)]
        inject = np.zeros((h*h, d*d), complex)
        inject[starts] = np.eye(d*d)
        x = solve(inject)
        for p in range(count):
            orders[p] -= x[starts]/2
            if p+1 < count:
                x = -solve(v@x)
    return orders


def compare(n):
    d = 2**n
    a = []
    for i in range(n):
        op = np.zeros((d, d))
        for x in range(d):
            op[x ^ (1 << i), x] = (-1)**((x % (1 << i)).bit_count())
        a.append(op)
    parity = np.diag([(-1)**x.bit_count() for x in range(d)])
    t = gram(n)
    predicted = sum(-4j*t[i, j]*np.kron(a[i], parity@a[j])
                    for i in range(n) for j in range(n))
    measured = literal(n)
    for p, m in enumerate(measured):
        data = m-np.eye(d*d)*np.trace(m)/(d*d)
        expected = predicted if p == 4 else 0
        error = abs(data-expected).max()
        print(f"n={n} order={p} residual={error:.3g} nonscalar={abs(data).max():.3g}")
        assert error < 5e-15
    assert np.linalg.eigvalsh(t).min() > 0


def exact(n):
    """Polynomial test in the monic path recurrence for a=1,b=0."""
    # Python integers, constant coefficient first.
    def poly(k):
        if k < 0:
            return [0]
        return [0 if (k-i) % 2 else (-1)**((k-i)//2)*comb((k+i)//2, i)
                for i in range(k+1)]

    row = [np.convolve(np.polynomial.polynomial.polyadd(
        np.array(poly(i), dtype=object), np.array(poly(i-1), dtype=object)),
        np.array(poly(n-i), dtype=object)).tolist() for i in range(n)]
    delta = [np.subtract(row[i], row[i-1], dtype=object) for i in range(1, n)]
    basis = [row[0], delta[0]]
    for i in range(2, n//2+1):
        basis.extend([delta[i-1], delta[n-i]])
    degrees = [max(k for k, c in enumerate(r) if c) for r in basis]
    assert len(set(degrees)) == n, degrees
    assert set(degrees) == set(range(n+1))-{n-2}


if __name__ == "__main__":
    compare(2)
    compare(3)
    for n in range(2, 66, 2):
        exact(n)
    print("independent polynomial rows for a=1, b=0, even n=2..64")
