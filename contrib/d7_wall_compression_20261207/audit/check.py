"""Independent literal-word checks for the two seven-state wall proposals."""
from collections import defaultdict, deque
from fractions import Fraction
from itertools import product
import json
from math import prod


# One-character words use X = XA and Y = XB. Every edge includes its adjoint.
A = 4
D = 1
WALK = Fraction(1, 2)
UNIT = 1 << 100


def heads_rules(heads, shared_sign=None):
    rules = []
    for head, bit in product(heads, "01"):
        speed = WALK if head in "AB" else 1
        parity = -1 if head in "AX" and bit == "1" else 1
        if heads == "ABX" and head == "X":
            if shared_sign is None:
                speed, parity = (2 if bit == "0" else 0), 1
            else:
                parity = 1 if bit == "0" else shared_sign
        if speed:
            rules.append((head + bit, bit + head, -speed * parity, "walk"))
    return rules


def frozen_rules(shared, shared_sign=None):
    heads = "ABX" if shared else "ABXY"
    second_express = "X" if shared else "Y"
    rules = heads_rules(heads, shared_sign)
    rules += [("PA", "PX", -1, "switch"), ("PB", "P" + second_express, -1, "switch"),
              ("A1", "B0", 1, "conversion"), ("0P", "XQ", 1, "left+"),
              (second_express + "P", "0Q", -1, "left-"),
              ("P0", "QA", 1, "right0"), ("PB", "Q0", 1, "right1")]
    return rules


def dimer_rules(q):
    return heads_rules("ABXY") + [
        ("WA", "WX", -1, "switch"), ("WB", "WY", -1, "switch"),
        ("A1", "B0", 1, "conversion"), ("0W", "X" + q, 1, "left+"),
        ("YW", "0" + q, -1, "left-"), ("W0", q + "A", 1, "right0"),
        ("WB", q + "0", 1, "right1"), (q + "W", "W" + q, 1, "bridge")]


def transitions(rules):
    table = defaultdict(list)
    for before, after, value, family in rules:
        table[before].append((after, value, family))
        table[after].append((before, value, family))
    return table


def neighbors(word, table):
    for j in range(len(word) - 1):
        for new, value, family in table.get(word[j:j+2], ()):
            yield word[:j] + new + word[j+2:], value, family


def pair_source(rules):
    halves = transitions([rule for rule in rules if rule[3].startswith(("left", "right"))])
    result = defaultdict(int)
    for excited, v, _ in neighbors("0P0", halves):
        for final, w, _ in neighbors(excited, halves):
            result[final] -= v * w
    return dict(result)


def all_shortest(start, end, table):
    queue = deque([start])
    distance, previous = {start: 0}, defaultdict(list)
    while queue:
        word = queue.popleft()
        d = distance[word] + 1
        if end in distance and d > distance[end]:
            break
        for new, value, family in neighbors(word, table):
            if new not in distance:
                distance[new] = d
                queue.append(new)
            if distance[new] == d:
                previous[new].append((word, value, family))

    def paths(word):
        if word == start:
            yield (), 1
        else:
            for parent, value, _ in previous[word]:
                for prefix, weight in paths(parent):
                    yield prefix + (word,), value * weight

    return sorted(paths(end))


def shortest_summary(start, end, rules, expected_count, expected_length, wall_energy=0):
    paths = all_shortest(start, end, transitions(rules))
    assert len(paths) == expected_count
    coefficient = Fraction(0)
    for path, weight in paths:
        assert len(path) == expected_length
        energies = [sum(A + D * (h in "XY") for h in word if h in "ABXY")
                    + wall_energy * word.count("Q") for word in path[:-1]]
        assert all(e > 0 for e in energies)
        coefficient += Fraction((-1)**(expected_length - 1) * weight, prod(energies))
    assert coefficient < 0
    return {"initial": start, "final": end, "moves": expected_length,
            "weight_with_onsite_detunings": str(coefficient),
            "shortest_paths": [list((start,) + path) for path, _ in paths]}


def insert_heads(data):
    return [data[:i] + h + data[i:] for i, h in product(range(len(data) + 1), "ABX")]


def carrier_response(rules, left, right):
    """Return an interval-certified solution of H_carrier x = physical pair source."""
    words = ["P" + l + "P" + r + "P"
             for l, r in product(insert_heads(left), insert_heads(right))]
    index = {word: j for j, word in enumerate(words)}
    # The factor of two makes every coefficient integral at the stated walks.
    scaled_rhs = [0] * len(words)
    for port, amplitude in pair_source(rules).items():
        if port == "0P0":
            continue
        s = "P" + left + port[0] + "P" + port[2] + right + "P"
        scaled_rhs[index[s]] += 2 * UNIT * amplitude
    base = transitions([rule for rule in rules if rule[3] in ("walk", "switch")])
    rows, diagonals = [], []
    for word in words:
        edges = [(index[new], int(2 * v)) for new, v, _ in neighbors(word, base)]
        diag = 2 * (2 * A + D * word.count("X"))
        rows.append(edges)
        diagonals.append(diag)
    margin = min(diag - sum(abs(v) for _, v in row) for diag, row in zip(diagonals, rows))
    assert margin > 0
    x = [0] * len(words)
    for _ in range(160):
        x = [(b - sum(v * x[k] for k, v in row)) // diag
             for b, row, diag in zip(scaled_rhs, rows, diagonals)]
    residual = max(abs(b - diag * u - sum(v * x[k] for k, v in row))
                   for b, diag, u, row in zip(scaled_rhs, diagonals, x, rows))
    error = Fraction(residual, UNIT * margin)
    assert error < Fraction(1, 10**25)
    scalar = -Fraction(sum(b * u for b, u in zip(scaled_rhs, x)), 2 * UNIT**2)
    return dict(zip(words, x)), error, scalar


def conversion_response(rules, before, after):
    x, e, _ = before
    y, f, _ = after
    flip = transitions([rule for rule in rules if rule[3] == "conversion"])
    numerator = 0
    count = 0
    for word, u in x.items():
        for new, _, _ in neighbors(word, flip):
            if new in y:
                numerator += u * y[new]
                count += 1
    error = count * (e * Fraction(max(map(abs, y.values())), UNIT)
                     + f * Fraction(max(map(abs, x.values())), UNIT) + e * f)
    return Fraction(numerator, UNIT**2), error


def interval(center, radius):
    scale = 10**18
    lo = (center - radius) * scale
    hi = (center + radius) * scale
    return [lo.numerator // lo.denominator, -((-hi.numerator) // hi.denominator)]


def code_check(n, eta):
    rules = frozen_rules(True, eta)
    vac = "0" * (n + 1)
    base = carrier_response(rules, vac, vac)
    # Each source consumes just one of the original cell's two zero endpoints.
    left = carrier_response(rules, "01" + "0" * (n - 1), vac)
    right = carrier_response(rules, vac, "1" + "0" * n)
    lc, le = conversion_response(rules, base, left)
    rc, re = conversion_response(rules, base, right)
    bound = -Fraction(1, (D+8)**2) + Fraction(4, 25*(D+5)**2)
    if eta is not None:
        assert lc + rc + le + re < bound
    else:
        assert abs(lc) <= le and rc + re < 0
        assert left[2] - base[2] > 2 * (left[1] + base[1])
    # Each pair source has l1 norm two in these physical word coordinates.
    return {"n": n, "shared_X_sign_on_1": eta, "literal_two_cell_dimension": len(base[0]),
            "left_flip": interval(lc, le), "right_flip": interval(rc, re),
            "periodic_flip": interval(lc + rc, le + re),
            "changed_left_word_scalar_cost": interval(left[2] - base[2], 2*(left[1]+base[1]))}


def main():
    d8_port = pair_source(frozen_rules(False))
    d7 = frozen_rules(True, 1)
    d7_port = pair_source(d7)
    assert d8_port == {"0P0": -2, "XPB": -1, "YPA": 1}
    assert d7_port == {"0P0": -2, "XPB": -1, "XPA": 1}
    report = {"d8_minus_CdaggerC_source": d8_port, "d7_minus_CdaggerC_source": d7_port,
              "parameters": {"a": A, "D": D, "w": str(WALK), "shared_Q_word_test_U": 100,
                             "elementary_bridge_halfport_conversion_moduli": 1},
              "merged_halfport_return": shortest_summary("0P00", "0P01", d7, 2, 5, 100),
              "code_interval_denominator": 10**18,
              "code_responses": [code_check(n, eta) for n, eta in product((1, 2), (1, -1, None))]}
    dimers = {}
    for q in "BY":
        rules = dimer_rules(q)
        split = shortest_summary("0WW00", "0W0W0", rules, 1, 4)
        split_left = shortest_summary("00WW", "0W0W", rules, 1, 4)
        translate = shortest_summary("0WW00", "00WW0", rules, 3, 6)
        predicted = -3 * (Fraction(WALK**2, (2*A)**5)
                          if q == "B" else Fraction(1, (2*(A+D))**5))
        assert translate["weight_with_onsite_detunings"] == str(predicted)
        dimers[q] = [split, split_left, translate]
    report["dimer_returns"] = dimers
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
