"""Check the material-charge and Bragg identities on the physical trimer bond."""
from cmath import exp
from fractions import Fraction
from itertools import product
import json
from math import gcd, pi, sin
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "d7_wall_compression_20261207"))
from trimer import DATA, HEADS, LETTERS, transitions


def check_positive(matrix):
    """Rational Schur test, including zero pivots of a semidefinite matrix."""
    rank = 0
    for j, row in enumerate(matrix):
        pivot = row[j]
        assert pivot >= 0
        if pivot == 0:
            assert all(value == 0 for value in row[j:])
            continue
        rank += 1
        for i in range(j+1, len(matrix)):
            if row[i]:
                multiplier = row[i] / pivot
                for k in range(i, len(matrix)):
                    matrix[i][k] -= multiplier * row[k]
    return rank


def bond_check(walk, conversion, bridge, penalty, port):
    """Check the exact local inequality underlying the uniform carrier-density bound."""
    weights = dict(unit=1, w=walk, g=conversion, h=bridge, **{"lambda": port})
    pairs = list(product(LETTERS, repeat=2))
    indices = {pair: i for i, pair in enumerate(pairs)}
    matrix = [[Fraction(0) for _ in pairs] for _ in pairs]
    current_supports = 0
    for before, after, sign, scale in transitions():
        i, j = indices[before], indices[after]
        matrix[i][j] = matrix[j][i] = sign * weights[scale]
        changes = [int(y not in DATA) - int(x not in DATA) for x, y in zip(before, after)]
        assert sum(changes) == 0
        is_walk = before[0] in HEADS and before[1] in DATA and after == before[::-1]
        assert changes[1]**2 == int(is_walk)
        current_supports += int(is_walk)
    for i, (left, right) in enumerate(pairs):
        left_head = int(left in HEADS)
        right_head = int(right in HEADS)
        high = left_head * right_head + int(left in ("A", "B") and right == "W")
        # Move the lower bounds for walks, switch, conversion, bridge and port
        # to the left of the literal bond inequality. On-site costs are separate.
        matrix[i][i] = (penalty * high + int(left == "W" and right in ("XA", "XB"))
                        + left_head + right_head + right_head + abs(conversion)*left_head
                        + bridge**2 / penalty * right_head
                        + 2 * port**2 / penalty * int(left == right == "W"))
    return dict(w=str(walk), g=str(conversion), h=str(bridge), U=str(penalty), port=str(port),
                dimension=len(matrix), positive_rank=check_positive(matrix),
                charge_transport_supports=current_supports)


def bragg_check(n, periods_per_segment=5):
    p = n + 3
    phases = [exp(2j*pi*j/p) for j in range(p)]
    cells = [tuple(int((j-r) % p < 3) for j in range(p)) for r in range(p)]
    assert len(set(cells)) == p
    amplitude = sum(phases[:3]) / p
    for r, cell in enumerate(cells):
        coefficient = sum(x*z for x, z in zip(cell, phases)) / p
        assert abs(coefficient - phases[r]*amplitude) < 1e-13
    assert abs(abs(amplitude) - sin(3*pi/p)/(p*sin(pi/p))) < 1e-13
    # The ring has p equally long domains, one for each translated pattern.
    word = tuple(x for cell in cells for x in cell * periods_per_segment)
    counts = [sum(word[j::p]) for j in range(p)]
    assert counts == [3*periods_per_segment]*p and sum(word)*p == 3*len(word)
    windows = {cell + cell[:1] for cell in cells}
    cyclic = word + word[:p]
    bad_windows = sum(cyclic[i:i+p+1] not in windows for i in range(len(word)))
    assert 0 < bad_windows <= p*p
    momenta = sorted({3*l % p for l in range(p)})
    assert len(momenta) == p//gcd(p,3)
    return dict(n=n, period=p, selected_pattern_count=len(cells),
                bragg_weight=round(abs(amplitude)**2, 12), twist_momenta_units_2pi_over_p=momenta,
                canceling_domain_ring_length=len(word), wrong_local_windows=bad_windows)


if __name__ == "__main__":
    tuples = [("1/2", "1/4", "2", "256", "1/8"), ("1", "-1/3", "-3", "32", "-1/2"),
              ("1/4", "1/4", "64", "16777216", "1/1024")]
    checks = [bond_check(*map(Fraction, row)) for row in tuples]
    assert all(row["charge_transport_supports"] == 8 for row in checks)
    print(json.dumps(dict(local_operator_checks=checks,
                          period_checks=[bragg_check(n) for n in (1, 2, 3, 6, 7, 12, 20)]),
                     indent=2))
