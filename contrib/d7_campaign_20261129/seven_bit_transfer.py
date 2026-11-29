"""Test direct reuse of two six-bit physical control tuples in a seven-bit cell.

The companion transfer and Fourier interpolation use exact rational arithmetic.
The only nonrational inputs are ground-state weights of the eight-vertex clock.
"""

import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, factorial, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "d7_all_n_20261129"))
from harmonic_witness import fourier_coefficients, modulus_upper
from path_transfer import hopping_matrix


def clock_weight_bounds(bits):
    """Enclose (2 - 2 cos(2 pi j / 9))/18 for j = 1, ..., 8."""
    lo, hi = F(3, 2), F(8, 5)
    for _ in range(bits):
        mid = (lo + hi) / 2
        if mid**3 - 3 * mid + 1 < 0:
            lo = mid
        else:
            hi = mid
    # 2 cos(2 pi / 9) is the unique root on this interval.
    # Both doublings are increasing on the enclosed positive arguments.
    twice = (lo**2 - 2, hi**2 - 2)
    assert twice[0] > 0
    fourth = tuple(x**2 - 2 for x in twice)
    first_four = [(lo, hi), twice, (F(-1), F(-1)), fourth]
    cosines = first_four + first_four[::-1]
    return [((2 - b) / 18, (2 - a) / 18) for a, b in cosines]


def certify(source, bits=192):
    controls = json.loads(source.read_text())
    assert controls["n"] == 6
    n = 7
    grid = 2**bits

    def floor_dyadic(x):
        return F(floor(x * grid), grid)

    weights = clock_weight_bounds(bits)
    w = [(lo + hi) / 2 for lo, hi in weights]
    profile_error = sum((hi - lo) / 2 for lo, hi in weights)
    mu, eta = F(controls["mu"]), F(controls["eta"])
    left, right = (tuple(map(F, controls[key])) for key in ("kappaL", "kappaR"))
    transfer = [[floor_dyadic(x) for x in row]
                for row in hopping_matrix(n, F(controls["mass"]))]
    onsite = [[(F(0), F(0)) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        onsite[i][i] = floor_dyadic(mu + eta * sum(w[i+1:])), F(0)
        if i + 1 < n:
            re, im = (floor_dyadic(l * sum(w[i+2:]) + r * sum(w[:i+1]))
                      for l, r in zip(left, right))
            onsite[i][i+1], onsite[i+1][i] = (re, im), (re, -im)

    # Two hopping entries and two onsite quadratures are rounded per entry.
    entry_error = F(4, grid) + profile_error * (abs(eta) + sum(map(abs, left + right)))
    bounds = [[abs(transfer[i][j]) + abs(transfer[j][i])
               + sum(map(abs, onsite[i][j])) + entry_error for j in range(n)]
              for i in range(n)]
    entry_bound = max(map(max, bounds))
    norm_bound = max(map(sum, bounds))
    # Telescoping the n! determinant monomials bounds every Fourier error.
    error = factorial(n) * n * entry_error * entry_bound**(n-1)
    coeffs = fourier_coefficients(transfer, onsite)
    assert coeffs[0][1] == 0
    constant_lower = abs(coeffs[0][0]) - error
    assert constant_lower > 0
    oscillation_upper = 2 * sum(modulus_upper(c, grid**2) + error for c in coeffs[1:])
    det_lower = constant_lower - oscillation_upper
    assert det_lower > 0
    # For Hermitian h, |det h| <= min_j |E_j| ||h||^(n-1).
    gap = det_lower / norm_bound**(n-1)
    return {
        "six_bit_input": source.name,
        "input_sha256": sha256(source.read_bytes()).hexdigest(),
        "target_payload_bits": n,
        "dyadic_bits": bits,
        "oscillation_over_constant_upper_millionths": ceil(oscillation_upper * 10**6 / constant_lower),
        "min_abs_energy_lower_in_1e_minus_15_tau": floor(gap * 10**15),
        "fermi_points_at_inherited_controls": 0,
    }


if __name__ == "__main__":
    sources = HERE.parent / "d7_larger_n_20261129" / "audit"
    cases = [certify(sources / f"input_n6_{point}.json") for point in ("chiral", "high_mass")]
    print(json.dumps(cases, indent=2))
