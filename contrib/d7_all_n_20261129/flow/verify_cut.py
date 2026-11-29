"""Direct small-n checks of the all-n seven-state single-cut band schedule.

The clock resolvent and the final n=4 chiral certificate use fractions.
Decimal Newton iteration only proposes the physical controls. Running this
script reproduces the JSON document on stdout, using the standard library.
"""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
import json
import math


def inverse(matrix):
    size = len(matrix)
    kind = type(matrix[0][0])
    work = [
        list(row) + [kind(i == j) for j in range(size)]
        for i, row in enumerate(matrix)
    ]
    for j in range(size):
        k = next(i for i in range(j, size) if work[i][j])
        work[j], work[k] = work[k], work[j]
        pivot = work[j][j]
        work[j] = [value / pivot for value in work[j]]
        for i in range(size):
            if i != j and work[i][j]:
                factor = work[i][j]
                work[i] = [x - factor * y for x, y in zip(work[i], work[j])]
    return [row[size:] for row in work]


def determinant(matrix):
    work = [row[:] for row in matrix]
    value = 1
    for j in range(len(work)):
        k = next((i for i in range(j, len(work)) if work[i][j]), None)
        if k is None:
            return 0
        if k != j:
            work[j], work[k] = work[k], work[j]
            value = -value
        pivot = work[j][j]
        value *= pivot
        for i in range(j + 1, len(work)):
            factor = work[i][j] / pivot
            for l in range(j + 1, len(work)):
                work[i][l] -= factor * work[j][l]
    return value


def hopping(n, mass):
    length = n + 1
    size = length**2
    coords = [divmod(i, length) for i in range(size)]
    matrix = [
        [
            F(2 * mass * ((i, j) == (k, l)) - (abs(i - k) + abs(j - l) == 1))
            for k, l in coords
        ]
        for i, j in coords
    ]
    resolvent = inverse(matrix)
    # Directly check every row of the inverse using the sparse original grid.
    for i, (r, s) in enumerate(coords):
        neighbours = [
            k for k, (rr, ss) in enumerate(coords) if abs(r - rr) + abs(s - ss) == 1
        ]
        assert all(
            2 * mass * resolvent[i][j] - sum(resolvent[k][j] for k in neighbours)
            == (i == j)
            for j in range(size)
        )
    source = n * length
    x = [row[source] for row in resolvent]
    scale = F(4, (2 * mass)**5)
    transfer = [
        [
            -2 / scale * sum(
                x[i * length + l] * resolvent[i * length + l][k * length + j]
                * x[k * length + j]
                for l in range(length) for k in range(length)
            )
            for j in range(n)
        ]
        for i in range(n)
    ]
    assert determinant(transfer)
    return transfer, scale


def decimal(value):
    return D(value.numerator) / D(value.denominator)


def data_profiles(clock):
    gamma = [sum(clock[i + 1:]) for i in range(len(clock) - 1)]
    ell = [sum(clock[i + 2:]) for i in range(len(clock) - 2)]
    right = [sum(clock[:i + 1]) for i in range(len(clock) - 2)]
    ratio = -ell[0] / right[0]
    beta = [l + ratio * r for l, r in zip(ell, right)]
    return gamma, right, beta, ratio


def onsite(gamma, beta, tau, eta):
    n = len(gamma)
    matrix = [[tau * 0 for _ in range(n)] for _ in range(n)]
    for i in range(n):
        matrix[i][i] = tau + eta * (gamma[i] - gamma[0])
    for i, value in enumerate(beta):
        matrix[i][i + 1] = matrix[i + 1][i] = value
    return matrix


def interpolation(n, kind):
    nodes = [kind(j) for j in range(1, n + 2)]
    sampling = [[kind(1)] + [z**k + z**(-k) for k in range(1, n + 1)] for z in nodes]
    return nodes, inverse(sampling)


def fourier(transfer, matrix, interpolant):
    nodes, transform = interpolant
    n = len(matrix)
    values = [
        determinant([[matrix[i][j] + z * transfer[i][j] + transfer[j][i] / z
                      for j in range(n)] for i in range(n)])
        for z in nodes
    ]
    return [sum(x * y for x, y in zip(row, values)) for row in transform]


def fields(gamma, beta, transfer, eta0, *, initial_tau=D(0)):
    n = len(gamma)
    interpolant = interpolation(n, D)

    def coefficients(tau, eta):
        return fourier(transfer, onsite(gamma, beta, tau, eta), interpolant)

    tau, eta = initial_tau, eta0
    step = D("1e-25")
    for iteration in range(15):
        current = coefficients(tau, eta)
        if max(abs(x) for x in current[:2]) < D("1e-70"):
            return tau, eta, current, iteration
        plus_t, minus_t = coefficients(tau + step, eta), coefficients(tau - step, eta)
        plus_e, minus_e = coefficients(tau, eta + step), coefficients(tau, eta - step)
        a, c = [(plus_t[j] - minus_t[j]) / (2 * step) for j in range(2)]
        b, d = [(plus_e[j] - minus_e[j]) / (2 * step) for j in range(2)]
        jac = a * d - b * c
        tau -= (d * current[0] - b * current[1]) / jac
        eta -= (a * current[1] - c * current[0]) / jac
    raise ArithmeticError("The reported high-precision root solve did not converge.")


def multiply(p, q):
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def tangent_polynomial(transfer, mat, right, phase):
    # Separate real and imaginary polynomials exactly in t=tan(k/2).
    n = len(mat)
    total_re, total_im = [F(0)] * (2 * n + 1), [F(0)] * (2 * n + 1)
    for perm in permutations(range(n)):
        parity = sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        re, im = [F((-1)**parity)], [F(0)]
        for i, j in enumerate(perm):
            sym = transfer[i][j] + transfer[j][i]
            anti = transfer[i][j] - transfer[j][i]
            imag = phase * right[i] if j == i + 1 else (
                -phase * right[j] if i == j + 1 else F(0)
            )
            rr = [mat[i][j] + sym, F(0), mat[i][j] - sym]
            ii = [imag, 2 * anti, imag]
            re, im = ([a - b for a, b in zip(multiply(re, rr), multiply(im, ii))],
                      [a + b for a, b in zip(multiply(re, ii), multiply(im, rr))])
        total_re = [x + y for x, y in zip(total_re, re)]
        total_im = [x + y for x, y in zip(total_im, im)]
    assert not any(total_im) and total_re[-1]
    return total_re


def trim(poly):
    while poly and not poly[-1]:
        poly.pop()
    return poly


def primitive(poly):
    if not poly:
        return []
    scale = math.lcm(*(a.denominator for a in poly))
    integers = [int(a * scale) for a in poly]
    divisor = math.gcd(*integers)
    return [F(a // divisor) for a in integers]


def sturm(poly):
    seq = [primitive(poly), primitive([i * poly[i] for i in range(1, len(poly))])]
    while len(seq[-1]) > 1:
        rem = seq[-2][:]
        modulus = seq[-1]
        while len(rem) >= len(modulus):
            k = len(rem) - len(modulus)
            q = rem[-1] / modulus[-1]
            for i, a in enumerate(modulus):
                rem[k + i] -= q * a
            trim(rem)
        assert rem, "The fixture has a repeated determinant root."
        seq.append(primitive([-a for a in rem]))
    return seq


def evaluate(poly, x):
    value = 0
    for a in reversed(poly):
        value = value * x + a
    return value


def variations(signs):
    signs = [s > 0 for s in signs if s]
    return sum(x != y for x, y in zip(signs, signs[1:]))


def real_boxes(poly):
    seq = sturm(poly)
    minus_inf = variations([p[-1] * (-1)**(len(p) - 1) for p in seq])
    plus_inf = variations([p[-1] for p in seq])
    intervals = []
    grid = [F(j, 16) for j in range(-128, 129)]
    for lo, hi in zip(grid, grid[1:]):
        vlo, vhi = evaluate(poly, lo), evaluate(poly, hi)
        assert vlo and vhi
        if (vlo > 0) != (vhi > 0):
            for _ in range(70):
                mid = (lo + hi) / 2
                vmid = evaluate(poly, mid)
                assert vmid
                if (vmid > 0) == (vlo > 0):
                    lo, vlo = mid, vmid
                else:
                    hi = mid
            intervals.append((lo, hi))
    assert len(intervals) == minus_inf - plus_inf == 4
    return intervals, [minus_inf, plus_inf]


def pair_margin(boxes):
    centres = []
    for a, b in boxes:
        t = (a + b) / 2
        centres.append(((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)))
    products = []
    for i, j in combinations_with_replacement(range(4), 2):
        x, y = centres[i]
        v, w = centres[j]
        radius = boxes[i][1] - boxes[i][0] + boxes[j][1] - boxes[j][0]
        products.append((x * v - y * w, x * w + y * v, radius))
    for power in range(10):
        margin = F(1, 10**power)
        if all((x - v)**2 + (y - w)**2 > (r + s + margin)**2
               for i, (x, y, r) in enumerate(products) for v, w, s in products[:i]):
            return margin
    raise ArithmeticError("No reported pair-product margin was proved.")


def main():
    mass = 8
    result = {}
    with localcontext() as ctx:
        ctx.prec = 100
        for n in (3, 4):
            raw, scale = hopping(n, mass)
            if n == 3:
                sqrt5 = D(5).sqrt()
                outer, inner = (D(5) - sqrt5) / 20, (D(5) + sqrt5) / 20
                clock = [outer, inner, inner, outer]
                eta0 = D(0)
            else:
                exact_clock = [F(x, 12) for x in (1, 3, 4, 3, 1)]
                clock = [decimal(x) for x in exact_clock]
                eta0 = (D(112) / 3).sqrt()
            gamma, right, beta, ratio = data_profiles(clock)
            tau, eta, modes, iterations = fields(
                gamma, beta, [[decimal(x) for x in row] for row in raw], eta0
            )
            item = {
                "mass": mass, "walk": 1, "u": str(F(1, (2 * mass)**2)),
                "scale_b": str(scale), "samples": "full rational square-grid inverse checked",
                "kappa_L": 1, "kappa_R_approx": str(+ratio),
                "limiting_Dirichlet_eta_approx": str(+eta0),
                "eta_decimal": str(eta), "tau_decimal": str(tau),
                "mu_decimal": str(tau - eta * gamma[0]), "Newton_iterations": iterations,
                "normalized_Laurent_coefficients_decimal": [str(x) for x in modes],
            }
            if n == 4:
                gamma_q, right_q, beta_q, ratio_q = data_profiles(exact_clock)
                # Freeze this finite physical point as three short rationals.
                # The exact certificate works independently of Newton's proposal.
                mu_q = F("-5.6731194967")
                eta_q = F("6.1900305241")
                phase = F("0.0000000046")
                mat = onsite(gamma_q, beta_q, mu_q + eta_q * gamma_q[0], eta_q)
                poly = tangent_polynomial(raw, mat, right_q, phase)
                boxes, variation = real_boxes(poly)
                margin = pair_margin(boxes)
                item["exact_chiral_fixture"] = {
                    "kappa_L": "1", "kappa_R_real": str(ratio_q),
                    "eta": str(eta_q), "mu": str(mu_q),
                    "kappa_R_imag": str(phase),
                    "unscaled_units": "multiply all four controls by W/262144 on the physical bond",
                    "tangent_polynomial_degree": len(poly) - 1,
                    "Sturm_variations_at_minus_plus_infinity": variation,
                    "all_four_distinct_real_tangent_root_boxes": [
                        [str(a), str(b)] for a, b in boxes
                    ],
                    "root_momenta_decimal": [
                        2 * math.atan(float((a + b) / 2)) for a, b in boxes
                    ],
                    "ten_pair_products_chord_margin_strictly_greater_than": str(margin),
                    "scope": "rational exact certificate for four simple leading-symbol momenta",
                }
            result[str(n)] = item
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
