"""Necessary coefficient inequalities for a self-inversive band with one free root pair."""
from math import comb

from flint import acb

from certify import chart, determinant_polynomial, lower_decimal, physical_matrices


def binomial(n, j):
    return comb(n, j) if 0 <= j <= n else 0


def laurent(poly, j):
    """Coefficient of degree 2n-j in the Bloch polynomial in the rotated chart."""
    size = poly.degree()
    units = (1, acb(0, -1), -1, acb(0, 1))
    # z^n det h = 4^-n (z+1)^2n P(-i(z-1)/(z+1)).
    total = acb(0)
    for k in range(size + 1):
        weight = sum((-1)**i * binomial(k, i) * binomial(size - k, j - i)
                     for i in range(j + 1))
        total += units[k % 4] * weight * poly[k]
    return total / 2**size


def bounds(n):
    inside = 2*n - 2
    for j in range(2, n + 1):
        a = binomial(inside, j - 1)
        b = inside * a - binomial(inside, j) + binomial(inside, j - 2)
        yield j, a, b


def first_harmonics(x, y):
    """First three coefficients after det(T) of det(I+uX+u²Y)."""
    x2 = x * x
    tr, tr2, tr3 = x.trace(), x2.trace(), (x2 * x).trace()
    return (tr, y.trace() + (tr*tr - tr2) / 2,
            tr * y.trace() - (x*y).trace() + (tr**3 - 3*tr*tr2 + 2*tr3) / 6)


def harmonic_test(data):
    onsite, transfer = physical_matrices(data)
    _, phase, matrices, origin, infinity = chart(onsite, transfer)
    poly = determinant_polynomial(matrices, origin, infinity)
    laurent_values = [laurent(poly, j) for j in range(data["n"] + 1)]
    inverse = transfer.inv()
    traces = first_harmonics(inverse * onsite, inverse * transfer.transpose())
    for j, traced in enumerate(traces[:data["n"]], start=1):
        transformed = phase**j * laurent_values[j] / laurent_values[0]
        if not (traced - transformed).contains(0):
            raise ArithmeticError("trace and Laurent harmonic enclosures disagree")
    coeff = [abs(z) for z in laurent_values]
    # |F_n| = |det T|, also when measured in a rotated chart.
    coeff[0] = coeff[0].intersection(abs(transfer.det()))
    if not coeff[0] > 0:
        raise ArithmeticError("top harmonic unresolved")
    violations = []
    for j, a, b in bounds(data["n"]):
        ceiling = a * coeff[1] + b * coeff[0]
        ratio = coeff[j] / ceiling
        if ratio > 1:
            violations.append({"harmonic_index": data["n"] - j,
                               "observed_over_necessary_ceiling_lower_bound": lower_decimal(ratio)})
    return violations
