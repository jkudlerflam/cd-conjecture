"""Four-state split prices. Exact support and neutral release columns."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

PAIRS = ("AB", "BA", "BB", "0A", "A0", "AA", "1B", "B1", "1A", "A1", "0B", "B0")
BAD = ("AB", "BA", "BB", "0AA", "AA0", "A0A", "B0A", "A0B")
V = {"1A": "B1", "A1": "1B", "B1": "1A", "1B": "A1"}


def support():
    # Evaluate at a=b=1. U, M fixed to one, release and walk nonzero.
    c = F(5, 9)
    rows = {"AB": {"AB": 1, "AA": c},
            "BA": {"BA": 1, "A0": -1, "AA": -c},
            "BB": {"BB": 1, "0A": -1, "A0": -1}}
    edges = set()
    for x, y in combinations(PAIRS, 2):
        d = sum(rows[i].get(x, 0) * rows[j].get(y, 0) *
                (1 if i == j else -F(4, 5) if "BB" not in (i, j) else 0)
                for i, j in product(rows, repeat=2))
        if d or V.get(x) == y or (x in ("B0", "B1", "0B", "1B") and y == x[::-1]):
            edges.add((x, y))
    assert len(edges) == 13, edges
    print("support", len(edges), sorted(edges))


def valid(word):
    p = word + word[:2]
    return not any(x in p for x in BAD)


def moves(word):
    for i in range(len(word)):
        z = word[i:] + word[:i]
        if z[:2] in V:
            y = V[z[:2]] + z[2:]
            y = y[-i:] + y[:-i]
            if valid(y):
                yield y


def lengths(word):
    if word == "A"*len(word):
        return [len(word)]
    z = word.replace("B", "1").replace("0", "1")
    i = z.index("1")
    return [len(x) for x in (z[i:]+z[:i]).split("1") if x]


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for i in range(1, n-k+2):
            for rest in compositions(n-i, k-1):
                yield (i,) + rest


def neutral(n):
    # Anchor an arbitrary marker at zero, leave repetitions in the test.
    for r in range(1, n//6+1):
        for gaps in compositions(n-5*r, r):
            patterns = [["1"] if j == 1 else
                        ["1"+"".join(bits)+"1" for bits in product("01", repeat=j-2)]
                        for j in gaps]
            for bits in product(*patterns):
                starts = [0]
                for j in gaps[:-1]:
                    starts.append(starts[-1]+5+j)
                yield "".join("AAAAA"+z for z in bits), starts, gaps


def test(n):
    counts = Counter()
    for word, starts, gaps in neutral(n):
        assert valid(word)
        actual = Counter()
        for z in moves(word):
            assert sorted(lengths(z)) == [4]+[5]*(len(starts)-1)
            for y in moves(z):
                if set(lengths(y)) <= {3, 5}:
                    actual[y] += 1
        expected = Counter({word: 2*len(gaps)-2*gaps.count(1)})
        for j, i in enumerate(starts):
            if gaps[j-1] >= 2 and gaps[j] >= 2:
                z = list(word)
                for k, letter in enumerate("B1AAA1B"):
                    z[(i+k-1) % n] = letter
                expected["".join(z)] += 2
        assert actual == expected, (word, actual, expected)
        counts[len(gaps)] += 1
    print(n, "anchored samples by marker count", sorted(counts.items()))


if __name__ == "__main__":
    support()
    for length in range(12, 20):
        test(length)
