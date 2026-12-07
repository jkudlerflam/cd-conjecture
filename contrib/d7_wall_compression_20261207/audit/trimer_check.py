"""Literal high-penalty source, mask isolation and full-Fock trimer checks."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
import json

from check import heads_rules, neighbors, transitions


SCALE = 1 << 88


def penalty(word):
    return sum((a in "ABXY" and b in "ABXY") or (a in "AB" and b == "W")
               for a, b in zip(word, word[1:] + word[:1]))


def ring_actions(word, table):
    for j, first in enumerate(word):
        k = (j + 1) % len(word)
        for new, amplitude, _ in table.get(first + word[k], ()):
            chars = list(word)
            chars[j], chars[k] = new
            yield "".join(chars), amplitude


def sources(word):
    pairs = transitions([("WW", "XB", 1, "pair"), ("WW", "YA", -1, "pair")])
    crossings = transitions([("AW", "WA", 1, "bridge"), ("BW", "WB", 1, "bridge")])
    sum_inverse = Fraction(0)
    active = defaultdict(Fraction)
    for high, amplitude in ring_actions(word, pairs):
        cost = penalty(high)
        assert cost in (1, 2)
        sum_inverse += Fraction(amplitude**2, cost)
        for low, bridge in ring_actions(high, crossings):
            if penalty(low) == 0:
                active[low] += Fraction(bridge * amplitude, cost)
    return sum_inverse, dict(active)


def mask_check(length):
    by_block = defaultdict(set)
    masks = 0
    sources_found = 0
    for bits in product("0W", repeat=length):
        word = "".join(bits)
        masks += 1
        leading, active = sources(word)
        paired_sites = sum(x == "W" and (word[i-1] == "W" or word[(i+1) % length] == "W")
                           for i, x in enumerate(word))
        assert leading == paired_sites
        expected = sum(all(word[(i+k) % length] == s for k, s in enumerate("WWW0"))
                       for i in range(length))
        assert len(active) == 2 * expected
        sources_found += len(active)
        for low, amplitude in active.items():
            assert abs(amplitude) == Fraction(1, 2)
            wall = tuple(i for i, b in enumerate(low) if b == "W")
            if len(wall) < 3:
                continue
            counts = []
            for left, right in zip(wall, wall[1:] + (wall[0] + length,)):
                counts.append(sum(low[i % length] in "ABXY" for i in range(left + 1, right)))
            by_block[(wall, tuple(counts))].add(word)
    assert max(map(len, by_block.values())) == 1
    return {"ring_length": length, "headless_masks": masks, "nonzero_oriented_source_words": sources_found,
            "low_blocks_with_at_least_three_W": len(by_block)}


class Matrix:
    """Strictly diagonally dominant carrier matrix with integral entries after doubling."""

    def __init__(self, diagonal, entries):
        self.diagonal = diagonal
        self.rows = [[] for _ in diagonal]
        for i, row in entries.items():
            self.rows[i] = list(row)
        self.margin = min(d - sum(abs(v) for _, v in row) for d, row in zip(diagonal, self.rows))
        assert self.margin >= 4

    def solve(self, rhs):
        x = [0] * len(rhs)
        for _ in range(70):
            x = [(2*b - sum(v * x[k] for k, v in row)) // d
                 for b, d, row in zip(rhs, self.diagonal, self.rows)]
        residual = max(abs(2*b - d*u - sum(v * x[k] for k, v in row))
                       for b, d, u, row in zip(rhs, self.diagonal, x, self.rows))
        assert residual <= 100
        return x


def literal_transfer(n):
    moves = heads_rules("ABXY") + [("WA", "WX", -1, "switch"), ("WB", "WY", -1, "switch")]
    base = transitions(moves)
    flip = transitions([("A1", "B0", 1, "conversion")])
    bitstrings = ["".join(v) for v in product("01", repeat=n)]
    cell = [bits[:i] + h + bits[i:] for bits, i, h in product(bitstrings, range(n + 1), "ABXY")
            if i < n or h in "XY"]
    words = ["W" + left + "W" + right + "W" for left, right in product(cell, repeat=2)]
    idx = {word: i for i, word in enumerate(words)}
    diagonal, entries, flips = [], {}, []
    for i, word in enumerate(words):
        # a=4, D=1, +1 termination on W-X/W-Y, matching the selector version.
        diagonal.append(2*(8 + word.count("X") + word.count("Y")
                           + word.count("WX") + word.count("WY")))
        entries[i] = [(idx[dest], int(2*weight)) for dest, weight, _ in neighbors(word, base)
                      if dest in idx]
        flips.append([idx[dest] for dest, _, _ in neighbors(word, flip) if dest in idx])
    matrix = Matrix(diagonal, entries)
    bits = [l+r for l, r in product(bitstrings, repeat=2)]
    pair = []
    for b in bits:
        src = [0] * len(words)
        src[idx["W" + b[:n] + "XWB" + b[n:] + "W"]] = SCALE
        src[idx["W" + b[:n] + "YWA" + b[n:] + "W"]] = -SCALE
        pair.append(src)
    x = [matrix.solve(v) for v in pair]
    y = [[sum(v[k] for k in edges) for edges in flips] for v in x]
    ry = [matrix.solve(v) for v in y]

    def gram(left, right, sign):
        return [[sign*sum(a*b for a, b in zip(u, v)) for v in right] for u in left]

    zero = gram(pair, x, -1)
    linear = gram(x, y, 1)
    quadratic = gram(y, ry, -1)
    return bits, zero, linear, quadratic


def geometric_transfer(n):
    # Positions of one species. The low path omits the rightmost vertex.
    size = 2*n+1
    diag = [4]*n + [6] + [5]*n
    hops = [(j, j+1, -1) for j in range(n-1)] + [(n+j, n+j+1, -2) for j in range(n)]
    hops += [(0, n, -2)]
    graph = defaultdict(list)
    for j, k, h in hops:
        graph[j].append((k, h))
        graph[k].append((j, h))
    diagonal, entries = [], {}
    for j, k in product(range(size), repeat=2):
        diagonal.append(2*(diag[j]+diag[k]))
        i = size*j + k
        entries[i] = [(size*next_j+k, h) for next_j, h in graph[j]]
        entries[i] += [(size*j+next_k, h) for next_k, h in graph[k]]
    matrix = Matrix(diagonal, entries)
    src = [0]*size**2
    src[size*(size-1)] = SCALE
    x = matrix.solve(src)
    rv = [matrix.solve([a if i % size == k else 0 for i, a in enumerate(x)]) for k in range(n)]
    return [[-2*sum(x[i]*v[i] for i in range(j*size, (j+1)*size))
             for v in rv] for j in range(n)]


def band_check(n):
    bits, zero, linear, quadratic = literal_transfer(n)
    transfer = geometric_transfer(n)
    mismatch = 0
    for j, before in enumerate(bits):
        for k, after in enumerate(bits):
            expected = quadratic[0][0] if j == k else 0
            diff = [i for i, (a,b) in enumerate(zip(before,after)) if a != b]
            if len(diff) == 2 and diff[0] < n <= diff[1] and before[diff[0]] != before[diff[1]]:
                p, q = diff
                expected += (-1)**before[p+1:q].count("1") * transfer[p][q-n]
            mismatch = max(mismatch, abs(quadratic[j][k] - expected))
    err0 = max(abs(z - (zero[0][0] if i == j else 0)) for i, row in enumerate(zero)
               for j,z in enumerate(row))
    err1 = max(abs(x) for row in linear for x in row)
    errors = [err0, err1, mismatch]
    assert max(errors) < SCALE**2 // 10**20
    # Every integer Jacobi solution above satisfied the checked residual.
    # The comparison here checks the two independently constructed outputs.
    return {"n": n, "full_code_dimension": len(bits), "matrix_errors_over_scale_squared": errors,
            "leading_transfer_float": [[float(Fraction(t, SCALE**2)) for t in row] for row in transfer]}


if __name__ == "__main__":
    cost, first = sources("00WWW00")
    assert cost == 3 and first == {"00XWB00": Fraction(1, 2), "00YWA00": Fraction(-1, 2)}
    print(json.dumps({"scale": SCALE, "a": 4, "D": 1, "w": "1/2", "WX_termination": 1,
                      "single_run_inverse_cost": str(cost),
                      "single_run_source": {w: str(v) for w,v in first.items()},
                      "mask_checks": [mask_check(n) for n in (8, 10, 12)],
                      "full_Fock_checks": [band_check(n) for n in (1, 2)]}, indent=2))
