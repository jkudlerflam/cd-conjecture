"""Exact, standard-library checks of the seven-state escort rules."""

import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path


DATA = "01"
HEADS = "AB"
BULK = DATA + HEADS + "Z"
EVENTS = ("wall", "conversion", "escort", "ordinary")


def physical_rules():
    # Each Hermitian edge is added to both adjacency lists.
    rules = []
    for bit in DATA:
        rules.append(("Z" + bit, bit + "Z", -1, "escort"))
        for head in HEADS:
            sign = 1 if head == "A" and bit == "1" else -1
            rules.append((head + bit, bit + head, sign, "ordinary"))
    rules.extend([
        ("1A", "0B", 1, "conversion"),
        ("ZP", "AQ", 1, "wall"),
        ("BP", "ZQ", -1, "wall"),
        ("P0", "QA", 1, "wall"),
        ("PB", "Q0", 1, "wall"),
    ])
    adjacent = defaultdict(list)
    for before, after, sign, event in rules:
        adjacent[before].append((after, sign, event))
        adjacent[after].append((before, sign, event))
    return adjacent


def moves(word, adjacent):
    for index in range(len(word) - 1):
        for after, sign, event in adjacent[word[index:index + 2]]:
            yield word[:index] + after + word[index + 2:], sign, event


def skeleton(word):
    return "".join("S" if letter in HEADS else "Z"
                   for letter in word if letter in "ABZ")


def legal(word):
    reduced = skeleton(word)
    return len(reduced) >= 2 and reduced[-2] == "Z" and set(reduced[:-2]) <= {"S"}


def check_grammar(adjacent):
    result = []
    for length in range(2, 7):
        words = 0
        transitions = 0
        for letters in product(BULK, repeat=length):
            word = "".join(letters)
            if not legal(word):
                continue
            words += 1
            for left, right in product("PQ", repeat=2):
                bracketed = left + word + right
                for other, _, _ in moves(bracketed, adjacent):
                    assert other[0] in "PQ" and other[-1] in "PQ"
                    assert legal(other[1:-1])
                    transitions += 1
        result.append(dict(bulk_sites=length, legal_bulk_words=words,
                           outgoing_moves_with_wall_states=transitions))
    return result


def shortest_returns(adjacent):
    path = ["1ZZP00", "1ZAQ00", "1ZAPB0", "Z1APB0", "Z1AP0B",
            "Z0BP0B", "Z0BP1A", "0ZBP1A", "0ZBPA1", "0ZZQA1", "0ZZP01"]
    for before, after in zip(path, path[1:]):
        assert any(other == after for other, _, _ in moves(before, adjacent))

    start, finish = path[0], path[-1]
    queue = deque([start])
    distance = {start: 0}
    polynomials = {start: Counter({((0,) * len(EVENTS), 1): 1})}
    while queue:
        here = queue.popleft()
        if here == finish:
            break
        for other, sign, event in moves(here, adjacent):
            length = distance[here] + 1
            if other not in distance:
                distance[other] = length
                polynomials[other] = Counter()
                queue.append(other)
            if distance[other] != length:
                continue
            for (degrees, product_sign), paths in polynomials[here].items():
                powers = list(degrees)
                powers[EVENTS.index(event)] += 1
                polynomials[other][tuple(powers), sign * product_sign] += paths
    assert distance[finish] == len(path) - 1
    assert set(polynomials[finish]) == {((4, 2, 2, 2), 1)}
    return dict(open_six_site_path=path, minimum_steps=distance[finish],
                shortest_paths=polynomials[finish][((4, 2, 2, 2), 1)],
                amplitude_monomial="wall^4 * conversion^2 * escort^2 * ordinary^2",
                product_sign=1)


def tag_energy(tags, size, left_pin, right_pin, binding):
    nearest = sum(b == a + 1 for a, b in zip(tags, tags[1:]))
    return -left_pin * (tags[0] == 0) - right_pin * (tags[-1] == size - 1) - binding * nearest


def tag_moves(tags, size):
    for index, tag in enumerate(tags):
        for destination in (tag - 1, tag + 1):
            if 0 <= destination < size and destination not in tags:
                new = list(tags)
                new[index] = destination
                yield tuple(new)


def neutral_three_tags():
    left_pin, right_pin, binding = 5, 7, 3
    checked = []
    for bits in range(3, 14):
        size = bits + 3
        initial = (0, size - 2, size - 1)
        reverse = (0, 1, size - 1)
        energies = {tags: tag_energy(tags, size, left_pin, right_pin, binding)
                    for tags in combinations(range(size), 3)}
        ground = min(energies.values())
        assert {tags for tags, energy in energies.items() if energy == ground} == {initial, reverse}
        shifts = [sum(Fraction(1, ground - energies[other]) for other in tag_moves(tags, size))
                  for tags in [initial, reverse]]
        assert shifts == [-Fraction(1, left_pin) - Fraction(1, binding),
                          -Fraction(1, right_pin) - Fraction(1, binding)]
        shortest = abs(sum(reverse) - sum(initial))
        for site in range(size - 2, 1, -1):
            assert (0, site - 1, size - 1) in tag_moves((0, site, size - 1), size)
        assert shortest == bits
        checked.append(dict(bits=bits, atlas_size=len(energies),
                            diagonal_second_order=[str(value) for value in shifts],
                            minimum_orientation_hops=shortest))
    return dict(left_pin=left_pin, right_pin=right_pin, binding=binding, cases=checked)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    adjacent = physical_rules()
    charges = {"0": 0, "1": 2, "A": -1, "B": 1, "Z": 0, "P": 0, "Q": 1}
    for before, values in adjacent.items():
        for after, _, _ in values:
            assert sum(charges[letter] for letter in before) == sum(charges[letter] for letter in after)
    result = dict(alphabet="01ABZPQ", charge=charges, two_tag_grammar=check_grammar(adjacent),
                  local_return=shortest_returns(adjacent), three_tag_neutral=neutral_three_tags())
    encoded = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
