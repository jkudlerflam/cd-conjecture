"""Finite-field certificates for generic nonresonance in a physical d=7 family.

Characteristic-zero coefficients use the real vacuum clock at mass two.
Each prime splits the common cyclotomic field of the clock and i.
Only a squarefree modular image is used to certify distinct pair products.
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np


def primes_in_progression(order, start):
    candidate = 1 + order * ((start + order - 2) // order)
    while True:
        if all(candidate % j for j in range(2, math.isqrt(candidate) + 1)):
            yield candidate
        candidate += order


def primitive_root_of_unity(order, prime):
    for base in range(2, prime):
        root = pow(base, (prime - 1) // order, prime)
        if all(pow(root, order // d, prime) != 1
               for d in range(2, order + 1) if order % d == 0):
            return root
    raise ValueError("Prime does not split the clock field")


def inverse_mod(matrix, p):
    size = len(matrix)
    augmented = np.concatenate((matrix % p, np.eye(size, dtype=np.int64)), axis=1)
    for col in range(size):
        pivots = np.flatnonzero(augmented[col:, col])
        if not len(pivots):
            raise ZeroDivisionError("Singular carrier modulo this prime")
        pivot = col + pivots[0]
        augmented[[col, pivot]] = augmented[[pivot, col]]
        row = augmented[col] * pow(int(augmented[col, col]), -1, p) % p
        augmented = (augmented - augmented[:, col, None] * row) % p
        augmented[col] = row
    return augmented[:, size:]


def physical_hopping(n, p):
    s = n + 1
    path = 2 * np.eye(s, dtype=np.int64)
    path -= np.eye(s, k=1, dtype=np.int64) + np.eye(s, k=-1, dtype=np.int64)
    unit = np.eye(s, dtype=np.int64)
    grid = np.kron(path, unit) + np.kron(unit, path)
    resolvent = inverse_mod(grid, p)
    assert np.array_equal(grid @ resolvent % p, np.eye(s * s, dtype=np.int64))
    x = resolvent[:, n*s]
    u = np.zeros((s*s, n), dtype=np.int64)
    v = np.zeros_like(u)
    for a in range(s*s):
        i, j = divmod(a, s)
        if i < n:
            u[a, i] = x[a]
        if j < n:
            v[a, j] = x[a]
    return (-2 * ((u.T @ resolvent) % p) @ v) % p


def physical_background(n, p, root, controls):
    mu, eta, real_l, imag_l, real_r, imag_r = controls
    period = n + 2
    order = math.lcm(period, 4)
    zeta = pow(root, order // period, p)
    imaginary = pow(root, order // 4, p)
    weights = [((2 - pow(zeta, j, p) - pow(zeta, -j, p))
                * pow(2 * period, -1, p)) % p for j in range(1, period)]
    assert sum(weights) % p == 1 and imaginary**2 % p == p - 1
    onsite = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        onsite[i, i] = (mu + eta * sum(weights[i+1:])) % p
        if i < n-1:
            left, right = sum(weights[i+2:]), sum(weights[:i+1])
            real = real_l * left + real_r * right
            imag = (imag_l * left + imag_r * right) * imaginary
            onsite[i, i+1], onsite[i+1, i] = (real+imag) % p, (real-imag) % p
    return onsite


def determinant_mod(matrix, p):
    matrix = matrix.copy() % p
    result = 1
    for col in range(len(matrix)):
        pivots = np.flatnonzero(matrix[col:, col])
        if not len(pivots):
            return 0
        pivot = col + pivots[0]
        if pivot != col:
            matrix[[col, pivot]] = matrix[[pivot, col]]
            result = -result
        lead = int(matrix[col, col])
        result = result * lead % p
        ratios = matrix[col+1:, col, None] * pow(lead, -1, p) % p
        matrix[col+1:, col:] = (matrix[col+1:, col:] - ratios * matrix[col, col:]) % p
    return result


def determinant_polynomial(t, m, p):
    degree = 2 * len(t)
    def value(z):
        return determinant_mod(z*z*t + z*m + t.T, p)
    differences = [value(z) for z in range(degree+1)]
    coefficients = [0] * (degree + 1)
    binomial = [1]
    for k in range(degree + 1):
        for j, c in enumerate(binomial):
            coefficients[j] = (coefficients[j] + differences[0]*c) % p
        differences = [(b-a) % p for a, b in zip(differences, differences[1:])]
        new = [0] * (len(binomial)+1)
        for j, c in enumerate(binomial):
            new[j] -= k*c
            new[j+1] += c
        binomial = [(v * pow(k+1, -1, p)) % p for v in new]
    if not coefficients[-1]:
        raise ZeroDivisionError("Transfer has singular leading determinant modulo prime")
    assert coefficients[0] == coefficients[-1] == determinant_mod(t, p)
    check_point = degree + 2
    assert sum(c * pow(check_point, j, p) for j, c in enumerate(coefficients)) % p == value(check_point)
    return [c * pow(coefficients[-1], -1, p) % p for c in reversed(coefficients)]


def pair_polynomial(monic, p):
    """Use Newton sums for the roots, then the roots' unordered pair products."""
    degree = len(monic) - 1
    count = degree * (degree + 1) // 2
    powers = [degree]
    for j in range(1, 2*count+1):
        total = sum(monic[k]*powers[j-k] for k in range(1, min(degree+1, j)))
        if j <= degree:
            total += j * monic[j]
        powers.append(-total % p)
    sums = [0] + [(powers[k]**2 + powers[2*k]) * pow(2, -1, p) % p
                  for k in range(1, count+1)]
    coefficients = [1]
    for k in range(1, count+1):
        total = sum(coefficients[k-j]*sums[j] for j in range(1, k+1))
        coefficients.append(-total * pow(k, -1, p) % p)
    return coefficients[::-1]


def repeated_factor_degree(poly, p):
    a = poly
    b = [(j*c) % p for j, c in enumerate(poly) if j]
    while b:
        while len(a) >= len(b):
            offset = len(a) - len(b)
            ratio = a[-1] * pow(b[-1], -1, p) % p
            for j, c in enumerate(b):
                a[offset+j] = (a[offset+j] - ratio*c) % p
            while a and a[-1] == 0:
                a.pop()
        a, b = b, a
    return len(a)-1


def check_symmetric_square(monic, poly, p):
    """Reconstruct the symmetric-square action in a monomial basis at small n."""
    degree = len(monic) - 1
    companion = np.eye(degree, k=-1, dtype=np.int64)
    companion[:, -1] = [-c % p for c in monic[:0:-1]]
    pairs = [(a, b) for a in range(degree) for b in range(a, degree)]
    index = {pair: i for i, pair in enumerate(pairs)}
    square = np.zeros((len(pairs), len(pairs)), dtype=np.int64)
    for col, (i, j) in enumerate(pairs):
        for a in np.flatnonzero(companion[:, i]):
            for b in np.flatnonzero(companion[:, j]):
                square[index[min(a, b), max(a, b)], col] += companion[a, i] * companion[b, j]
    identity = np.eye(len(pairs), dtype=np.int64)
    for point in range(len(pairs)+1):
        value = sum(c * pow(point, j, p) for j, c in enumerate(poly)) % p
        assert value == determinant_mod(point * identity - square, p)


WITNESSES = {
    "density_and_imaginary_LL": (1, 0, 0, 1, 0, 0),
    "two_swaps_and_no_fields": (0, 0, 1, 0, 0, 1),
    "one_complex_LL_swap": (0, 0, 1, 1, 0, 0),
    "pure_imaginary_swaps_control": (0, 0, 0, 1, 0, -1),
}


def certify(n):
    order = math.lcm(n+2, 4)
    pair_count = n * (2*n+1)
    for trial, prime in enumerate(primes_in_progression(order, max(65000, 2*pair_count + 1))):
        if trial == 8:
            raise AssertionError(f"No joint positive witnesses for n={n}")
        # All matrix products use residues <p and inner dimension <=(n+1)^2.
        assert 4 * (n+1)**2 * prime**2 < np.iinfo(np.int64).max
        omega = primitive_root_of_unity(order, prime)
        degrees = {}
        try:
            t = physical_hopping(n, prime)
            for key, controls in WITNESSES.items():
                m = physical_background(n, prime, omega, controls)
                monic = determinant_polynomial(t, m, prime)
                products = pair_polynomial(monic, prime)
                if n <= 4:
                    check_symmetric_square(monic, products, prime)
                degrees[key] = repeated_factor_degree(products, prime)
        except ZeroDivisionError:
            continue
        if all(degrees[k] == 0 for k in WITNESSES if k != "pure_imaginary_swaps_control"):
            assert degrees["pure_imaginary_swaps_control"] > 0
            return dict(n=n, prime=prime, cyclotomic_generator=omega,
                        determinant_leading_mod_p=determinant_mod(t, prime),
                        number_of_pair_products=pair_count, gcd_degrees=degrees)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-n", type=int, default=12)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = dict(controls_order=["mu","eta","ReL","ImL","ReR","ImR"], witnesses=WITNESSES,
                mass=2, cases=[certify(n) for n in range(2, args.max_n+1)])
    output = json.dumps(data, indent=2) + "\n"
    if args.output:
        args.output.write_text(output)
    print(output, end="")
