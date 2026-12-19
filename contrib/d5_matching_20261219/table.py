"""Exact local coefficients with an arithmetic check of every cyclic run type."""

from itertools import product
from sympy import Rational as Q, sqrt, radsimp


def reduce_q(x):
    return radsimp(x).expand()


data = "01"
species = "BA"
alphabet = data + species
d = dict(zip(alphabet, (Q(1), Q(4), Q(1, 2), Q(1, 2))))
v = (sqrt(11377) - 95) / 84
w = -Q(21, 40)*v
left = {"0": (-1, -1), "1": (2, 2), "B": (2, Q(27, 80)), "A": (0, 0)}
right = {"0": (0, 0), "1": (0, 0), "B": (0, 0), "A": (v, w)}
ell = {"0": 0, "1": Q(3, 10), "B": -Q(1, 20)}
rho = {"0": Q(1, 2), "1": Q(1, 5), "A": Q(11, 20) + v + w}


def gram(x, y, i, j):
    return reduce_q((left[x][i] + right[y][i]) *
                    (left[x][j] + right[y][j]) / (d[x] + d[y]))


for x, y in product("01B", "01A"):
    assert reduce_q(gram(x, y, 0, 1) - ell[x] - rho[y]) == 0

local = {}
for x, s, y in product(alphabet, species, alphabet):
    if "AB" in x+s+y:
        continue
    i = species.index(s)
    a = ell[x] if x in data else 0
    b = rho[y] if y in data else 0
    local[x, s, y] = reduce_q(a + b - gram(x, y, i, i))

price = Q(3, 16)
scale = {
    "B": reduce_q(price / (local["0", "B", "A"] - local["1", "B", "A"])),
    "A": reduce_q(price / (local["B", "A", "0"] - local["B", "A", "1"])),
}
for key, val in local.items():
    local[key] = reduce_q(scale[key[1]]*val)
for x, s, y in product(data, species, data):
    assert local[x, s, y] == 0

# Normalize the 1BA1 price (before the WW return) to 1/8.
j = local["1", "B", "A"]
k = local["B", "A", "1"]
pba = reduce_q(Q(1, 8) - j - k)
pbb = reduce_q(Q(7, 16) + j - local["0", "B", "B"] - local["B", "B", "A"])
paa = reduce_q(Q(7, 16) + k - local["A", "A", "1"] - local["B", "A", "A"])
prices = {"BB": pbb, "AA": paa, "BA": pba}


def run(word):
    """Input includes both outer bits."""
    value = 0
    for i in range(1, len(word) - 1):
        value += local[tuple(word[i-1:i+2])]
        pair = word[i:i+2]
        value += prices.get(pair, 0)
        if pair == "BA":
            value -= 1 / (d[word[i-1]] + d[word[i+2]])
    return reduce_q(value)


def check():
    for letter in species:
        assert scale[letter] > 0
    print("squared amplitudes and direct prices")
    for name, a in {**scale, **prices}.items():
        print(name, f"{float(a):.12g}")
    for word in ("B", "A", "BB", "AA", "BA", "BBA", "BAA", "BBAA"):
        values = []
        for i, j in product(data, repeat=2):
            x = i + word + j
            h = run(x)
            zero = len(word) == 1 or x in ("0BA0", "1BA1", "0BBAA1")
            assert (h == 0 if zero else h > Q(1, 50)), (x, h)
            values.append(float(h))
        print(f"{word:5}", " ".join(f"{v:10.7f}" for v in values))
    for s in species:
        slope = reduce_q(prices[s+s] + local[s, s, s])
        assert slope > Q(1, 50)
        print("extra", s, f"{float(slope):.10f}")


if __name__ == "__main__":
    check()
