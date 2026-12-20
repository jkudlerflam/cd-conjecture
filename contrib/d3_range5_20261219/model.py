"""Physical five-site qutrit interaction, last site varying fastest."""
from itertools import product

import numpy as np

BITS = "01"
ABC = BITS + "C"


def words(n, letters=ABC):
    return map("".join, product(letters, repeat=n))


def injection(x):
    """Projected inverse on the two trailing bits, and bare couplings."""
    m = np.diag([1 + 2*x]*3 + [1 + x])
    for i, j, weight in [(0, 1, 4), (0, 2, 8), (1, 3, 8)]:
        m[i, j] = m[j, i] = x / weight
    gmat = np.linalg.solve(m, [0, 0, 0, 1]).reshape(2, 2)
    return gmat, 2*x**3*np.linalg.inv(gmat) if x else np.zeros((2, 2))


def terms(x, g, eta, nu, large, guard, select=None):
    """Each key is (input, output). A shorter word has identity on the right."""
    G, B = injection(x)
    raw = {}

    def add(src, value, dst=None):
        if select is not None and select != layer:
            return
        if dst is None:
            dst = src
        assert len(src) == len(dst) <= 5
        raw[src, dst] = raw.get((src, dst), 0) + value
        if src != dst:
            raw[dst, src] = raw.get((dst, src), 0) + value.conjugate()

    z = large
    assert guard > 2*g > 0
    delta = 2*g/(guard - 2*g)
    layer = 6
    add("CCCCC", z**6)
    for b in BITS:
        add("C"+b+"CCC", z**6*delta/2)
    add("C0CCC", 0.5j*z**6*delta, "C1CCC")
    layer = 4
    for b in BITS:
        add(b+"1CCC", z**4)
    layer = 2
    for b in BITS:
        add("C"+b+"CCC", z**2)
    add("CCCC", z**2)
    add("CCCC0", z**2/2, "CCCC1")
    for pair in words(2):
        if pair != "00":
            add(pair+"CCC", x*z**2)
        if pair != "11":
            add("CCC"+pair, x*z**2)
    add("1CCC0", x*z**2/4, "1CCC1")
    add("CCC00", x*z**2/4, "CCC01")

    layer = 3
    add("00CCC", np.sqrt(guard)*z**3, "CCCCC")
    layer = 1
    add("CC11C", np.sqrt(15*g)*z, "1CCCC")
    add("00CCC", x*z, "C1CCC")
    for s, r in words(2, BITS):
        add(s+"CC"+s+"C", B[int(s), int(r)]*z, "1CCC"+r)

    layer = 0
    add("C", 3)
    add("CC", -6 + 2)
    add("CCC", 3 - 4 + guard + x*x*G[1, 1]/2 + x**8*nu)
    for s in BITS:
        add("C"+s+"CC", eta)
        for b in BITS:
            add("CC"+s+"C"+b, -eta)
    for d, b in words(2, BITS):
        for s in BITS:
            sign = -1 if s == "0" and b == "1" else 1
            add(d+"C"+s+b, -sign, d+b+"C"+s)
        add(d+"C0"+b, g, d+"C1"+str(1-int(b)))
    layer = "beta"
    for b in BITS:
        add("0"+b, -1j*(-1)**int(b)*x**8*g**4, "1"+str(1-int(b)))
    return raw


def matrix(*args):
    indices = {s: i for i, s in enumerate(words(5))}
    H = np.zeros((3**5, 3**5), complex)
    for (src, dst), a in terms(*args).items():
        for tail in words(5-len(src)):
            H[indices[dst+tail], indices[src+tail]] += a
    return H


if __name__ == "__main__":
    H = matrix(0.17, 0.05, 0.031, 0.19, 7., 4.)
    assert np.array_equal(H, H.T.conjugate())
    print("diagonal, reversible pairs", np.count_nonzero(H.diagonal()),
          np.count_nonzero(np.triu(H, 1)))
