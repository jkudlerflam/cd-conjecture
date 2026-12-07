"""Exact scalar thresholds and direct finite-junction tests for the eight-state wall."""
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "d8_wall_band_20261204"))
from check_finite import carrier, pair_hamiltonian
from flint import fmpq, fmpq_mat


def bounds(target, penalty, walk):
    short_lower = (1 - 1 / (4 - 2 * walk)) / (penalty + 9)**(2 * (target - 1))
    target_upper = Fraction(3, (penalty + 4)**(2 * target))
    return short_lower, target_upper


def sufficient(target, penalty, walk):
    lo, hi = bounds(target, penalty, walk)
    return 2 * lo > 5 * (target + 1) * hi


def finite_junctions(target, penalty, walk):
    assert sufficient(target, penalty, walk)
    w = fmpq(walk.numerator, walk.denominator)
    upper = bounds(target, penalty, walk)[1]
    defect_budget = fmpq(upper.numerator, upper.denominator)
    kappa = 5 * defect_budget

    @lru_cache(None)
    def tree(m):
        return carrier(m, penalty, 4, w, termination=1)

    @lru_cache(None)
    def pair_return(m, l):
        matrix = pair_hamiltonian(tree(m), tree(l))
        index = (2*m - 1) * (2*l)
        source = fmpq_mat(matrix.nrows(), 1)
        source[index, 0] = 1
        return matrix.solve(source)[index, 0]

    wall_mu = 2 * pair_return(target, target) - kappa * (target + 1)
    lengths = range(1, target + 3)
    for m, l in product(lengths, repeat=2):
        cost = wall_mu + kappa * (m + 1) - 2 * pair_return(m, l)
        if m == target and l == target:
            assert cost == 0
        elif m == target:
            assert cost >= -2 * defect_budget
        else:
            assert cost >= 3 * defect_budget
    return dict(target_bulk_sites=target, penalty=penalty, walk=str(walk),
                tested_junctions=len(lengths)**2)


def main():
    thresholds = []
    for target, walk in product((4, 8, 13, 18, 40), (Fraction(1, 2), Fraction(1))):
        first = next(d for d in range(1, 8*target + 1) if sufficient(target, d, walk))
        thresholds.append(dict(target_bulk_sites=target, walk=str(walk), first_sufficient_integer=first))
    grids = [finite_junctions(m, d, Fraction(w)) for m, d, w in ((3, 16, 1), (4, 13, "1/2"), (5, 32, 1))]
    print(json.dumps(dict(scalar_thresholds=thresholds, exact_finite_comparisons=grids), indent=2))


if __name__ == "__main__":
    main()
