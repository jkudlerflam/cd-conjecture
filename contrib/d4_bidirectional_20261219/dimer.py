"""Check both kinds of Schur return and enumerate all regular group words."""
from functools import reduce
from itertools import product

import numpy as np


def k(*args):
    return reduce(np.kron, args)


I = np.eye(2)
X = I[::-1]
Z = np.diag([1., -1.])
H = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
D = (np.eye(4)+k(Z, X))/2
head = np.column_stack([k(I[:, s], H[:, 1-s]) for s in (0, 1)])
wrong = k(I[:, 0], H[:, 0])[:, None]
swap = k(np.diag([1, 0]), Z)


def at(op, i, n):
    return k(np.eye(2**i), op, np.eye(2**(n-2-i)))


def check():
    col = swap@head
    assert np.linalg.norm(col-np.column_stack([wrong, np.zeros(4)])) < 1e-14
    for a, b in product((0, 1), repeat=2):
        G = (sum(at(D, i, 6) for i in (1, 2, 3))
             +a*at(D, 0, 6)+b*at(D, 4, 6))
        E = k(head if a else np.eye(4), wrong, head if b else np.eye(4))
        C = E.T@np.linalg.solve(G, E)
        assert np.linalg.norm(C-(3/4, 7/11, 15/26)[a+b]*np.eye(len(C))) < 1e-12

    gammas = [at(k(Z, X), i, 5) for i in range(4)]
    G = sum(at(D, i, 5) for i in range(4))
    J = np.eye(32)
    A, B, C, D4 = gammas
    total = A+B+C+D4
    L = A@C+A@D4+B@D4
    assert np.array_equal(L@L, 3*J)
    assert np.array_equal(G@(4*J-total)@(6*J+L), 33*J)
    u = k(head, wrong, H)
    v = k(I, wrong, head[:, ::-1])
    assert np.linalg.norm(v.T@np.linalg.solve(G, u)-(2*np.sqrt(2)/11)*np.eye(4)) < 1e-12
    print("four single-bond inversions and the full dimer hop passed")


def regular(w):
    return all(w[i-1] == w[i] or w[i] == w[(i+1) % len(w)] for i in range(len(w)))


def move(w, i):
    v = list(w)
    j = (i+1) % len(w)
    v[i], v[j] = v[j], v[i]
    return tuple(v)


def enumerate_moves(n):
    diag = hop = words = 0
    for w in product((0, 1), repeat=n):
        if not regular(w):
            continue
        words += 1
        count = 0
        for i in range(n):
            if w[i] == w[(i+1) % n]:
                continue
            v = move(w, i)
            assert not regular(v)
            for j in range(n):
                if v[j] == v[(j+1) % n]:
                    continue
                u = move(v, j)
                if not regular(u):
                    continue
                if i == j:
                    assert u == w
                    diag += 1
                else:
                    assert (j-i) % n in (1, n-1)
                    count += 1
        expected = 0
        for i in range(n):
            a,b,c,d,e = (w[(i+j) % n] for j in range(5))
            if a == d == e and b == c and a != b and w[(i+5) % n] == a:
                expected += 1
            if a == b == e and c == d and a != c and w[i-1] == a:
                expected += 1
        assert expected == count
        hop += count
    print(n, "sites", words, "words", diag, "returns", hop, "directed hops")


if __name__ == "__main__":
    check()
    for n in range(8, 15):
        enumerate_moves(n)
