"""Direct rational check of the extra square on the complete regular space."""
import sys
from fractions import Fraction as F
from collections import defaultdict
import rods

rods.TERMS = (rods.TERMS[0], rods.TERMS[1], {"11": "BA"})


def source(w):
    L = len(w)
    return ("B" not in w and w.count("A") == 4*rods.count(w, "1AAAA1")
            and "AAAA11AAAA" not in w+w[:min(9, L-1)] and L >= 7)


def verify(L):
    # In rods.rows the extra non-fast column is included on active words.
    rods.active = lambda w: True
    good, fast, gram = rods.rows(L)
    n = count = 0
    for w in good:
        if not source(w) or not w.count("A"):
            continue
        n += 1
        assert not any(gram[2, w].values()), w
        expected = defaultdict(F)
        for i in range(L):
            if rods.cut(w, i, 4) == "AAAA":
                y = rods.put(w, i, "A11A")
                expected[y] += F(1, 4)
                count += 1
        actual = {v: a for (j, v), a in gram[1, w].items() if j == 2 and a}
        assert actual == expected, (w, actual, expected)
    print(L, len(good)+len(fast), n, count, flush=True)


if __name__ == "__main__":
    for L in range(7, int(sys.argv[1])+1):
        verify(L)
