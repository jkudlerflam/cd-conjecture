"""Independent trimer certificates by rational Sylvester solves and finite fields."""

from itertools import product
import json
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat, nmod_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "d8_arbitrary_chirality_20261207"))
from modular import (
    PRIME, band_polynomial, check_companion_square, fingerprint, symmetric_square,
)


def rational_transfer(n, penalty):
    """Use the one-rail characteristic polynomial to invert X -> HX + XH."""
    size = 2 * n + 1
    # Physical path order runs from D_(n-1) to D_0, then X_0 to X_n.
    rail = fmpq_mat(size, size)
    for j in range(size):
        rail[j, j] = 4 + (penalty if j >= n else 0) + int(j == n)
        if j + 1 < size:
            hop = fmpq(-1, 2) if j < n - 1 else -1
            rail[j + 1, j] = rail[j, j + 1] = hop
    polynomial = rail.charpoly()
    identity = fmpq_mat(size, size)
    for j in range(size):
        identity[j, j] = 1
    powers = [identity]
    for j in range(size):
        powers.append(-rail * powers[-1])
    reflected = fmpq_mat(size, size)
    for j, power in enumerate(powers):
        reflected += polynomial[j] * power
    inverse = reflected.inv()

    def sylvester(rhs):
        # H^k X-X(-H)^k satisfies this recurrence when HX+XH=rhs.
        difference = fmpq_mat(size, size)
        total = fmpq_mat(size, size)
        for j in range(size):
            difference = rail * difference + rhs * powers[j]
            total += polynomial[j + 1] * difference
        solution = -total * inverse
        assert rail * solution + solution * rail == rhs
        return solution

    source = fmpq_mat(size, size)
    source[size - 1, n - 1] = 1
    first = sylvester(source)
    transfer = fmpq_mat(n, n)
    for j in range(n):
        col = n - 1 - j
        rhs = fmpq_mat(size, size)
        for row in range(size):
            rhs[row, col] = first[row, col]
        second = sylvester(rhs)
        for i in range(n):
            row = n - 1 - i
            transfer[i, j] = -2 * sum(
                first[row, k] * second[row, k] for k in range(size)
            )
    return transfer


def definite_endpoint(transfer, field, phase, sign, current):
    """Sylvester's criterion on the realification of sign H(k), k=0 or pi."""
    n = transfer.nrows()
    real = sign * phase * (transfer + transfer.transpose())
    for i in range(n):
        real[i, i] -= sign * field
    matrix = fmpq_mat(2 * n, 2 * n)
    for i, j in product(range(n), repeat=2):
        matrix[i, j] = matrix[n + i, n + j] = real[i, j]
        imaginary = sign * current * (int(j == i + 1) - int(i == j + 1))
        matrix[n + i, j] = imaginary
        matrix[i, n + j] = -imaginary
    # Rational elimination of a real symmetric matrix, with all pivots positive.
    for i in range(2 * n):
        pivot = matrix[i, i]
        if pivot <= 0:
            raise ArithmeticError(f"endpoint {phase} lost definiteness at pivot {i}")
        for j in range(i + 1, 2 * n):
            multiplier = matrix[j, i] / pivot
            for k in range(j, 2 * n):
                matrix[k, j] = matrix[j, k] - multiplier * matrix[i, k]
                matrix[j, k] = matrix[k, j]


def modular_transfer(matrix):
    def reduce(value):
        return int(value.p) * pow(int(value.q), -1, PRIME) % PRIME

    return nmod_mat(matrix.nrows(), matrix.ncols(),
                    [reduce(value) for value in matrix.entries()], PRIME)


def check(n, exponent):
    penalty = 8 * (n + 1)
    transfer = rational_transfer(n, penalty)
    field = fmpq(1, 10**exponent)
    # Both endpoints are strictly definite, with opposite signs.
    for current in (0, field):
        definite_endpoint(transfer, field, 1, -1, current)
        definite_endpoint(transfer, field, -1, 1, current)

    reduced = modular_transfer(transfer)
    u = pow(10, -exponent, PRIME)
    reciprocal = band_polynomial(reduced, -u, 0, PRIME)
    assert reciprocal.gcd(reciprocal.derivative()).degree() == 0
    polynomial = band_polynomial(reduced, -u, u, PRIME)
    check_companion_square(polynomial)
    chiral = symmetric_square(polynomial)
    real = symmetric_square(reciprocal)
    assert chiral.gcd(chiral.derivative()).is_one()
    assert real.gcd(real.derivative()).degree() >= n - 1
    return dict(n=n, D=penalty, e_and_chi="1e-" + str(exponent),
                chiral_and_real_endpoint_negative_indices=[n, 0],
                certified_simple_crossings=2*n, unordered_products=chiral.degree(),
                real_product_gcd_degree=real.gcd(real.derivative()).degree(),
                chiral_product_gcd_degree=0, chiral_product_sha256=fingerprint(chiral))


if __name__ == "__main__":
    data = dict(prime=PRIME, walk="1/2", mass=4, termination=1,
                cases=[check(2, 15), check(8, 66)])
    print(json.dumps(data, indent=2))
