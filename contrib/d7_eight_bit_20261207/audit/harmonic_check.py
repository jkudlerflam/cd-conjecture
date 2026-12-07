"""Independent Fourier-ratio test from determinants at rational circle points."""
import argparse
from decimal import ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
import json
from math import comb, isqrt
from pathlib import Path

from rational_check import directed, rounded_matrices
from harmonic_witness import fourier_coefficients


def bounds(j):
    c = lambda k: comb(12, k) if 0 <= k <= 12 else 0
    a2 = c(j - 2)
    a1 = 12*a2 - c(j - 1) + c(j - 3)
    a0 = c(j) - 12*c(j - 1) + 78*a2 + 12*c(j - 3) - c(j - 4)
    return a0, a1, a2


def check(data, bits):
    n = data["n"]
    assert n == 8
    t, m, den, err = rounded_matrices(data, bits, False)
    max_row_sum = max(sum(abs(a) + abs(b) + abs(t[i][j]) + abs(t[j][i])
                          for j, (a, b) in enumerate(row)) for i, row in enumerate(m))
    # Supremum of determinant error on |z|=1 also bounds every Fourier error.
    error = n*err*(F(max_row_sum, den) + err)**(n - 1)
    hopping = [[F(x, den) for x in row] for row in t]
    onsite = [[(F(a, den), F(b, den)) for a, b in row] for row in m]
    coeffs = fourier_coefficients(hopping, onsite)[::-1]
    sizes = []
    for x, y in coeffs:
        squared = (x*x + y*y)*den**2
        root = isqrt(squared.numerator // squared.denominator)
        sizes.append((max(F(0), F(root, den) - error), F(root + 1, den) + error))
    assert sizes[0][0] > 0
    ratio = {}
    for j in range(3, n + 1):
        weights = bounds(j)
        lo = sizes[j][0] / sum(w*v[1] for w, v in zip(weights, sizes))
        hi = sizes[j][1] / sum(w*v[0] for w, v in zip(weights, sizes))
        ratio[str(j)] = [directed(lo, ROUND_FLOOR), directed(hi, ROUND_CEILING)]
    return {"input": data, "coefficient_bits": bits,
            "uniform_fourier_error_upper": directed(error, ROUND_CEILING),
            "observed_over_twelve_unit_ceiling": ratio}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--bits", type=int, default=384)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    encoded = json.dumps(check(json.loads(args.input.read_text()), args.bits), indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")
