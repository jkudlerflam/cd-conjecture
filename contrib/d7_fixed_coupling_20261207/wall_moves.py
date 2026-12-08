"""Check the marker-gap invariant, literal paths, and the finite-ring dimer coefficient."""

import json
import sys
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "d7_wall_compression_20261207"))
from trimer import transitions


# Use X,Y for X_A,X_B in the short words below.
short = {"XA": "X", "XB": "Y"}
letters = "01ABXYW"
rules = {}
for before, after, sign, parameter in transitions():
    before, after = ("".join(short.get(x, x) for x in pair) for pair in (before, after))
    rules[before, after] = rules[after, before] = (sign, parameter)
rules["01", "10"] = (1j, "current")
rules["10", "01"] = (-1j, "current")


def cyclic_min(values):
    return min((values[i:] + values[:i] for i in range(len(values))), default=())


def gap_counts(word):
    data = [i for i, x in enumerate(word) if x in "01"]
    doubled = word * 2
    gaps = [doubled[i+1:j] for i, j in zip(data, data[1:] + [data[0]+len(word)])] if data else []
    return [(gap.count("W"), len(gap)-gap.count("W")) for gap in gaps]


def necklace(word):
    return cyclic_min(tuple(w % 2 for w, _ in gap_counts(word)))


def invariant_check():
    checks = 0
    for context in product(letters, repeat=4):
        exterior = "".join(context)
        for before, after in rules:
            assert necklace(before + exterior) == necklace(after + exterior)
            checks += 1
    return checks


def counting_check(n):
    cells = 2
    length = (n+3)*cells
    target = necklace(("WWW" + "0"*n)*cells)
    accepted = clean = 0
    for data in combinations(range(length), n*cells):
        nondata = sorted(set(range(length)) - set(data))
        for symbols in product("HW", repeat=3*cells):
            chars = ["0"]*length
            for i, symbol in zip(nondata, symbols):
                chars[i] = symbol
            word = "".join(chars)
            counts = gap_counts(word)
            if cyclic_min(tuple(w % 2 for w, _ in counts)) != target:
                continue
            accepted += 1
            one = sum(w == 1 for w, _ in counts)
            excess = sum(max(w-3*(w % 2), 0) for w, _ in counts)
            heads = word.count("H")
            singletons = sum(c == "W" and word[i-1] != "W" and word[(i+1) % length] != "W"
                             for i, c in enumerate(word))
            anomalous = sum(w != 3*(w % 2) or h > 0 for w, h in counts)
            assert 2*one == excess + heads and anomalous <= 3*singletons
            if not singletons:
                assert heads == anomalous == 0
                clean += 1
    assert clean == n+3
    return {"n": n, "L": length, "coarse_words_in_necklace": accepted, "singleton_free_words": clean}


def apply(word, position, after):
    i, j = position % len(word), (position+1) % len(word)
    assert (word[i] + word[j], after) in rules
    updated = list(word)
    updated[i], updated[j] = after
    return "".join(updated)


def staggered_data(word):
    return sum(1 if i % 2 == 0 else -1 for i, x in enumerate(word) if x in "01")


def staggered_check(n, cells):
    # Start on the first datum after an odd gap and distribute all remaining
    # markers by pairs. This lists every gap sequence with this choice of origin.
    data_count = n * cells
    reference = [int((i + 1) % n == 0) for i in range(data_count)]
    headless_count = 0
    for locations in combinations_with_replacement(range(data_count), cells):
        lengths = reference.copy()
        for gap in locations:
            lengths[gap] += 2
        word = "".join("0" + "W" * length for length in lengths)
        assert abs(staggered_data(word)) == cells
        headless_count += 1

    target = ("WWW" + "0" * n) * cells
    state = apply(target, 1, "XB")
    last_remote_marker = (cells // 2) * (n + 3) + 2
    for position in range(2, last_remote_marker):
        state = apply(state, position, state[position + 1] + "B")
    assert necklace(state) == necklace(target)
    assert state.count("X") == state.count("B") == 1
    assert state.count("0") == data_count and state.count("W") == 3 * cells - 2
    for left, right in zip(state, state[1:] + state[:1]):
        assert not (left in "ABXY" and right in "ABXY")
        assert not (left in "AB" and right == "W")
    assert staggered_data(state) == 0
    return {"n": n, "J": cells, "headless_gap_sequences": headless_count,
            "absolute_headless_sum": cells, "two_head_sum": staggered_data(state)}


def paths(n, cells):
    data = ["".join(str((k*n+i) % 2) for i in range(n)) for k in range(cells)]
    target = "".join("WWW"+bits for bits in data)
    word = target[1:] + target[:1]  # begins at the last WW of a trimer
    length = len(word)
    state = apply(word, 0, "XB")
    state = apply(state, -1, "WA")
    for i in range(1, length-1):
        state = apply(state, i, state[i+1] + "B")
    state = apply(state, length-2, "WY")
    state = apply(state, length-1, "WW")
    assert state == word[1:] + word[:1]

    state, pos = word, 0
    for step in range(n*cells):
        datum = state[(pos+2) % length]
        assert datum in "01"
        state = apply(state, pos, "XB")
        state = apply(state, pos+1, datum+"B")
        state = apply(state, pos, datum+"X")
        state = apply(state, pos+1, "WW")
        counts = gap_counts(state)
        assert sum(w == 1 for w, _ in counts) == int(step < n*cells-1)
        if step < n*cells-1:
            pos += 1
            while state[(pos+2) % length] == "W":
                pos += 1
    assert state == word[2:] + word[:2]
    return {"n": n, "J": cells, "one_site_winding_flips": length+2,
            "two_site_dimer_winding_flips": 4*n*cells}


def solve(matrix, rhs):
    rows = [row[:] + [y] for row, y in zip(matrix, rhs)]
    size = len(rows)
    for i in range(size):
        pivot = rows[i][i]
        assert pivot > 0
        for j in range(i+1, size):
            if rows[j][i]:
                factor = rows[j][i] / pivot
                rows[j][i:] = [x-factor*y for x, y in zip(rows[j][i:], rows[i][i:])]
    result = [Fraction(0)]*size
    for i in range(size-1, -1, -1):
        result[i] = (rows[i][-1]-sum(x*y for x,y in zip(rows[i][i+1:-1], result[i+1:]))) / rows[i][i]
    return result


def hopping_neighbors(interior, w):
    word = "W"+interior+"W"
    for i in range(len(word)-1):
        for (before, after), (sign, parameter) in rules.items():
            if before != word[i:i+2] or parameter not in ("unit", "w"):
                continue
            new = word[:i] + after + word[i+2:]
            yield new[1:-1], sign*(w if parameter == "w" else 1)


def transfer(n, w=Fraction(1, 2), a=4, D=1):
    # Once both WW supports are removed the same two fixed W bound an n+2 site
    # interval. In the all-zero, g=0 carrier Green function the species order
    # is fixed. First take the ordered A,B sector and then count its partner.
    sites = n+2
    states = []
    for i,j in combinations(range(sites), 2):
        if j == i+1:
            continue
        for left, right in product("AX", "BY"):
            if j == sites-1 and right == "B":
                continue
            word = ["0"]*sites
            word[i], word[j] = left, right
            states.append("".join(word))
    index = {word: i for i, word in enumerate(states)}
    matrix = [[Fraction(0)]*len(states) for _ in states]
    for word, i in index.items():
        matrix[i][i] = Fraction(2*a+D*(word.count("X")+word.count("Y"))+int(word[0]=="X"))
        for new, coeff in hopping_neighbors(word,w):
            if new in index:
                matrix[i][index[new]] += coeff
    assert all(matrix[i][j] == matrix[j][i] for i,j in combinations(range(len(states)),2))
    vectors = []
    for fresh in ("XB"+"0"*n, "0XB"+"0"*(n-1)):
        source = [Fraction(0)]*len(states)
        for new, coeff in hopping_neighbors(fresh,w):
            if new in index:
                source[index[new]] += coeff
        vectors.append(source)
    inverse_second = solve(matrix, vectors[1])
    coefficient = -2*sum(x*y for x,y in zip(vectors[0], inverse_second))
    bound = -2*w/(2*a+D+1)
    assert coefficient <= bound
    return {"n": n, "a": a, "D": D, "w": str(w), "one_orientation_states": len(states),
            "coefficient_in_lambda_squared_over_U_squared": str(coefficient), "upper_bound": str(bound)}


if __name__ == "__main__":
    print(json.dumps({"directed_six_site_invariant_checks": invariant_check(),
                      "target_necklaces": [counting_check(n) for n in (1,2,3)],
                      "odd_n_staggered": [staggered_check(n, j) for n in (1,3,5) for j in (2,4)],
                      "literal_paths": [paths(n, j) for n in (1,2,3,4) for j in (2,3)],
                      "microscopic_Schur_coefficients": [transfer(n) for n in (2,3,4)]}, indent=2))
