"""Recheck the nine-mode example by a block solve and a disjoint complex root cover."""
import json
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "d8_arbitrary_chirality_20261207"))
from audit_intervals import (arb, band_velocity, cayley_determinant, ctx, disk_cover,
                             fmpq, lower_decimal, physical_transfer)
sys.path.insert(0, str(HERE.parent / "d8_wall_band_20261204"))
from check_finite import transfer


def main():
    ctx.prec = 2048
    n, penalty = 11, 16384
    t = physical_transfer(n, penalty)
    exact = transfer(n, penalty, termination=1)
    assert all(t[i, j].contains(arb(exact[i, j])) for i in range(n) for j in range(n))
    strength = arb(fmpq(1, 10**42))
    polynomial, matrix = cayley_determinant(t, strength, strength)
    points = disk_cover(polynomial, 512)
    assert polynomial.degree() == 22 and len(points) == 18
    angles = [2*q.atan() for q in points]
    sums = [x+y for x, y in combinations_with_replacement(angles, 2)]
    chord = min((2 * abs(((x-y)/2).sin())).lower() for x, y in combinations(sums, 2))
    assert len(sums) == 171 and chord > 0
    derivative = polynomial.derivative()
    speeds = [band_velocity(derivative, matrix, q) for q in points]
    assert sum(v > 0 for v in speeds) == sum(v < 0 for v in speeds) == 9
    report = dict(n=n, D=penalty, transfer_entries_checked=n*n, complex_disks=polynomial.degree(),
                  real_roots=len(points), pair_sums=len(sums), minimum_chord_lower=lower_decimal(chord),
                  minimum_abs_slope_over_abs_T00_lower=lower_decimal(min(abs(v).lower() for v in speeds)))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
