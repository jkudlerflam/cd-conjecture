"""Exact seam and translation test of the parity-dressed half twist."""
from itertools import product


def twist(word, l):
    # Return L times prefactor and phase in units of pi/L.
    total = 0
    f = 0
    p = 0
    for j, q in enumerate(word):
        p += j*q
        total += q
        f += (-1 if total % 2 else 1)
    assert total % 2 == 0
    return (f if l % 2 else len(word)), l*p


def test(L):
    checked = 0
    for word in product([-1, 0, 1, 2], repeat=L):
        Q = sum(word)
        if Q % 2:
            continue
        for l in [-3, -2, 1]:
            f, p = twist(word, l)
            g, r = twist(word[1:]+word[:1], l)
            # Left relabelling is evaluation of T W T^* on the original word.
            a, b = divmod(r-p+l*Q, L)
            assert b == 0 and g == (-1 if a % 2 else 1)*f
            checked += 1
    print(L, checked)


if __name__ == '__main__':
    for size in range(3, 9):
        test(size)
