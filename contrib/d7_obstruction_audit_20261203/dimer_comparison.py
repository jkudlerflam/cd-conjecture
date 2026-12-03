"""Test the isolated-dimer interpretation on both certified six-bit physical inputs."""

from fractions import Fraction
import json
from pathlib import Path
import sys


AUDIT = Path(__file__).resolve().parents[1] / "d7_larger_n_20261129" / "audit"
sys.path.insert(0, str(AUDIT))
from algebraic_n5 import coefficient_enclosures, isolate_chart, strict_sign
from algebraic_n6 import clock, rounded_hopping
from physical import onsite_matrix


def compare(input_file):
    data = json.loads(input_file.read_text())
    n = data["n"]
    assert n == 6
    mass, mu, eta = (Fraction(data[key]) for key in ("mass", "mu", "eta"))
    left, right = ([Fraction(x) for x in data[key]] for key in ("kappaL", "kappaR"))
    bits = 320
    weights, _, weight_error = clock(bits)
    transfer, transfer_error, _ = rounded_hopping(n, mass, bits)
    background = onsite_matrix(weights, mu, eta, left, right)
    onsite_error = 7 * weight_error * (abs(eta) + 2 * sum(map(abs, left + right)))
    # The published errors bound absolute row and column sums. Zeroing selected
    # entries of the exact and rounded matrices preserves these upper bounds.
    symbol_error = onsite_error + 2 * transfer_error
    paired_transfer = [
        [value if i + j == n - 1 else 0 for j, value in enumerate(row)]
        for i, row in enumerate(transfer)
    ]
    diagonal = [
        [value if i == j else (0, 0) for j, value in enumerate(row)]
        for i, row in enumerate(background)
    ]
    variants = [
        ("full", transfer, background),
        ("paired transfer, full background", paired_transfer, background),
        ("full transfer, diagonal background", transfer, diagonal),
        ("isolated dimers", paired_transfer, diagonal),
    ]
    counts = []
    for name, hopping, onsite in variants:
        polynomial, _ = coefficient_enclosures(hopping, onsite, symbol_error, bits - 32)
        assert strict_sign(polynomial[-1])
        # The two charts cover the full circle. isolate_chart checks the seams
        # and proves that each bracket has one simple zero.
        count = sum(len(isolate_chart(chart, 40)[0])
                    for chart in (polynomial, polynomial[::-1]))
        counts.append(count)
        print(f"{input_file.stem}: {name}: {count} simple Fermi points")
    assert counts == [10, 0, 0, 0]


if __name__ == "__main__":
    for witness in ("input_n6_chiral.json", "input_n6_high_mass.json"):
        compare(AUDIT / witness)
