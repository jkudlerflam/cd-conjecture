"""Exhaustive rooted neutral words and independent leg inversions."""
from collections import Counter
from fractions import Fraction
from itertools import product
import numpy as np
from compile import C, change
from wall import triples
from release import regular, counts


def gaps(L):
    if not L:
        yield ()
    for d in range(2, L-1):
        for tail in gaps(L-d-2):
            yield (d,)+tail


def neutral(u):
    return all(a != C or u[i-1] == C or b == C for i, a, b, _ in triples(u))


def P(u):
    return regular(u) and not counts(u)[C, 0, C]


def images(u, src, dst):
    for i, a, b, c in triples(u):
        if (a, b, c) == src:
            yield change(u, i, *dst)


def leading(u):
    terms = Counter()
    for v in images(u, (1, 0, C), (C, 0, C)):
        if regular(v):
            for q in images(v, (C, 0, C), (1, 0, C)):
                if P(q) and neutral(q):
                    terms[q] += Fraction(1, counts(v)[C, 0, C])
    for v in images(u, (0, 0, C), (C, C, C)):
        c = counts(v)
        if not (c[1, C, C] or c[C, C, 1] or c[C, 1, C]):
            for q in images(v, (C, C, C), (0, 0, C)):
                if P(q) and neutral(q):
                    terms[q] += Fraction(1, c[C, C, C])
    assert set(terms) <= {u}
    return terms[u]


def offdiag(u):
    for i, a, b, c in triples(u):
        if (a, b) == (C, 1):
            yield change(u, i, 0, C)
        if (a, b) == (0, C):
            yield change(u, i, C, 1)
        if a == C and b == 0 and c < C:
            yield change(u, i, 1, C, 1-c)
        if a == 1 and b == C and c < C:
            yield change(u, i, C, 0, 1-c)
        if a == C and b < C:
            yield change(u, i, C, 1-b)


def check(L):
    total = good = sources = 0
    for ks in gaps(L):
        for data in product(range(2), repeat=sum(ks)-2*len(ks)):
            words, expected = [], []
            j = 0
            for k in ks:
                words.append((C, C, 0)+data[j:j+k-2]+(0,))
                j += k-2
            u = sum(words, ())
            total += 1
            assert P(u) and neutral(u)
            gain = leading(u)
            valid = all(k >= 4 and z[-2] == 1 for z, k in zip(words, ks))
            assert gain <= len(ks)
            assert (gain == len(ks)) == valid
            if not valid:
                continue
            good += 1
            assert not list(filter(regular, offdiag(u)))
            assert not list(images(u, (0, 0, C), (C, C, C)))
            released = []
            for v in images(u, (1, 0, C), (C, 0, C)):
                assert regular(v) and counts(v)[C, 0, C] == 1
                assert [q for q in images(v, (C, 0, C), (1, 0, C)) if P(q)] == [u]
                for q in filter(regular, offdiag(v)):
                    if P(q):
                        released.append(q)
                    else:
                        assert counts(q)[C, 0, C] and not any(
                            r for r in images(q, (C, 0, C), (1, 0, C))
                            if P(r) and neutral(r))
            for j, (z, k) in enumerate(zip(words, ks)):
                if k >= 5 and z[-3] == 0:
                    v = words.copy()
                    v[j] = z[:-3]+(C, 1, 0)
                    expected.append(sum(v, ()))
            assert sorted(expected) == sorted(released)
            sources += len(released)
    print(L, total, good, sources)


def leg(n):
    # Spin basis is ordered as on the physical tape with C removed.
    dim = 2**(n+1)
    H = np.eye((n+1)*dim, dtype=complex)*3
    Y = np.array([[0, -1j], [1j, 0]])
    for j in range(n+1):
        S = slice(dim*j, dim*(j+1))
        H[S, S] += 0.11*np.kron(np.kron(np.eye(2**j), Y), np.eye(2**(n-j)))
        if j == n:
            continue
        for i in range(dim):
            x = (i >> (n-j-1)) & 1
            s = (i >> (n-j)) & 1
            v = i ^ (1 << (n-j)) ^ ((1-s) << (n-j-1))
            assert (v >> (n-j-1)) & 1 == (x ^ (1-s))
            H[dim*(j+1)+v, dim*j+i] = H[dim*j+i, dim*(j+1)+v] = -1
    ids = np.arange(n*dim+1, (n+1)*dim, 2)
    R = np.linalg.inv(H)[np.ix_(ids, ids)]
    assert np.max(abs(R - R[0, 0]*np.eye(dim//2))) < 1e-12
    print(n, "%.12f" % R[0, 0].real)


if __name__ == '__main__':
    print("L rooted_words selected emitted")
    for L in range(8, 15):
        check(L)
    print("n scalar_return m=3 w=1 h=.11")
    for n in range(7):
        leg(n)
