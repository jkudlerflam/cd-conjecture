"""Check the uncontacted and contacted inverses for arbitrary central swap columns."""
from fractions import Fraction
from itertools import product

from dimer import I, D, X, Z, head, k, at, np


def rational(a, b, sign):
    flags = list(product((0, 1), repeat=2))
    rows = []
    for i, j in flags:
        row = []
        for r, s in flags:
            if (i, j) == (r, s):
                val = 1+a*i+b*j+int((-1)**(i+j) == sign)
            else:
                val = Fraction(int((i != r)+(j != s) == 1), 2)
            row.append(Fraction(val))
        rows.append(row+[Fraction(int(i+j == 0))])
    for i in range(4):
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j in range(4):
            if j != i:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i])]
    return tuple(r[-1] for r in rows)


def check():
    R, C, S = (at(k(Z, X), i, 4) for i in range(3))
    J = np.eye(16)
    inverse = ((3*J-C)@(3*J+R@S)-4*(R+S))/8
    assert np.array_equal(inverse@(3*J+C+R+S), 2*J)
    for a, b in product((0, 1), repeat=2):
        pos = rational(a, b, 1)
        neg = rational(a, b, -1)
        print(a, b, pos[0], neg[0])
        if not a+b:
            continue
        G = (sum(at(D, i, 6) for i in (1, 2, 3))
             +a*at(D, 0, 6)+b*at(D, 4, 6))
        A, B = (head if c else np.eye(4) for c in (a, b))
        E = k(A, np.eye(4), B)
        full = E.T@np.linalg.solve(G, E)
        diag = float(pos[0])*D+float(neg[0])*(np.eye(4)-D)
        expected = k(np.eye(A.shape[1]), diag, np.eye(B.shape[1]))
        if a+b == 1:
            j = 1 if a else 2
            assert pos[j] == neg[j]
            flip = at(k(Z, X), 3 if a else 1, 6)
            expected += float(pos[j])*(E.T@flip@E)
        assert np.linalg.norm(full-expected) < 1e-12
    print("all exterior and middle matrix elements passed")


if __name__ == "__main__":
    check()
