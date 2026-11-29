"""Independent seven-state path, Fourier and cut-valuation checks.

Builds the physical two-clock grid in its original order and solves by
rational LDL^T. The imported companion evaluator is a comparison target.
Small exact checks only; Python standard library.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
import hashlib
import json
from math import factorial, isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
TEAM = HERE.parent
REPO = TEAM.parent.parent


def factor(rows):
    """Exact LDL^T for an SPD rational matrix."""
    size = len(rows)
    lower = [[F(i == j) for j in range(size)] for i in range(size)]
    diag = []
    for i in range(size):
        for j in range(i):
            lower[i][j] = (rows[i][j] - sum(
                lower[i][k] * diag[k] * lower[j][k] for k in range(j)
            )) / diag[j]
        diag.append(rows[i][i] - sum(lower[i][k] ** 2 * diag[k] for k in range(i)))
        assert diag[-1] > 0
    return lower, diag


def solve(factored, rhs):
    lower, diag = factored
    size = len(rhs)
    tmp = []
    for i in range(size):
        tmp.append(rhs[i] - sum(lower[i][j] * tmp[j] for j in range(i)))
    result = [F(0)] * size
    for i in reversed(range(size)):
        result[i] = tmp[i] / diag[i] - sum(lower[j][i] * result[j] for j in range(i + 1, size))
    return result


def literal_grid(n, mass, hop=F(1)):
    """The four square-grid edges are walks of the two physical heads."""
    points = [(i, j) for i in range(n + 1) for j in range(n + 1)]
    rows = [[2 * F(mass) if p == q else
             -F(hop) * (abs(p[0] - q[0]) + abs(p[1] - q[1]) == 1)
             for q in points] for p in points]
    kernel = factor(rows)
    source = [F(p == (n, 0)) for p in points]
    x = solve(kernel, source)
    transfer = [[F(0) for _ in range(n + 1)] for _ in range(n + 1)]
    for j in range(n + 1):
        r = [value if p[1] == j else F(0) for p, value in zip(points, x)]
        response = solve(kernel, r)
        for (i, _), left, right in zip(points, x, response):
            transfer[i][j] -= 2 * left * right
    return transfer


def det(matrix):
    a = [row.copy() for row in matrix]
    result = F(1)
    for i in range(len(a)):
        pivot = next((j for j in range(i, len(a)) if a[j][i]), None)
        if pivot is None:
            return F(0)
        if pivot != i:
            result = -result
            a[i], a[pivot] = a[pivot], a[i]
        d = a[i][i]
        result *= d
        for j in range(i + 1, len(a)):
            ratio = a[j][i] / d
            for k in range(i + 1, len(a)):
                a[j][k] -= ratio * a[i][k]
    return result


def sign(x):
    return (x > 0) - (x < 0)


def arith_poly(values):
    """Lagrange interpolation in ascending powers at distinct rational points."""
    size = len(values)
    result = [F(0)] * size
    for i, (x, y) in enumerate(values):
        basis = [F(1)]
        for j, (other, _) in enumerate(values):
            if i != j:
                next_basis = [F(0)] * (len(basis) + 1)
                for k, coeff in enumerate(basis):
                    next_basis[k] -= other * coeff / (x - other)
                    next_basis[k + 1] += coeff / (x - other)
                basis = next_basis
        for k, value in enumerate(basis):
            result[k] += y * value
    return result


def sturm(p, lo, hi):
    def at(q, x):
        return sum(a * x**i for i, a in enumerate(q))

    def clean(q):
        while q and not q[-1]:
            q.pop()
        return q

    assert at(p, lo) and at(p, hi)
    chain = [p, clean([i * x for i, x in enumerate(p) if i])]
    while chain[-1]:
        rem, divisor = chain[-2].copy(), chain[-1]
        while rem and len(rem) >= len(divisor):
            diff = len(rem) - len(divisor)
            coeff = rem[-1] / divisor[-1]
            for i, a in enumerate(divisor):
                rem[i + diff] -= coeff * a
            clean(rem)
        chain.append([-a for a in rem])

    def variations(x):
        signs = [sign(y) for q in chain if (y := at(q, x))]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    return variations(lo) - variations(hi)


def zero_field(T):
    n = len(T)
    values = []
    for z in map(F, range(1, n + 2)):
        values.append((z + 1 / z, det([[z * T[i][j] + T[j][i] / z
                                       for j in range(n)] for i in range(n)])))
    poly = arith_poly(values)
    assert all(not p for i, p in enumerate(poly) if (i - n) % 2)
    minors = [F(1)]
    h = [[T[i][j] + T[j][i] for j in range(n)] for i in range(n)]
    for size in range(1, n + 1):
        minors.append(det([row[:size] for row in h[:size]]))
    assert all(minors)
    neg = sum(a * b < 0 for a, b in zip(minors, minors[1:]))
    return {"inertia_at_zero": [n - neg, neg], "open_interval_cosine_roots": sturm(poly, F(-2), F(2)),
            "simple_root_at_half_pi": bool(not poly[0] and poly[1]),
            "no_endpoint_roots": True}


def moment(p, q):
    return F(factorial(2 * p + 2 * q + 2), factorial(2 * p + 1) * factorial(2 * q + 1))


def cut_valuations(n, cut):
    """Enumerate permutations and z assignments at a cut; dummy real data.

    Nonzero physical upper links are a common multiplier of the lowest
    d_2 coefficient, so unit dummy links suffice to test its integer part.
    """
    best = [None] * (n + 1)
    total = [F(0)] * (n + 1)
    for perm in permutations(range(n)):
        parity = (-1) ** sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        choices = []
        for i, j in enumerate(perm):
            options = [(1, n - 1 - i + j, -moment(n - i, j) / 4),
                       (-1, n - 1 + i - j, -moment(n - j, i) / 4)]
            if i == j or (abs(i - j) == 1 and min(i, j) != cut):
                options.append((0, 0, F(1)))
            choices.append(options)
        for terms in product(*choices):
            q = sum(t[0] for t in terms)
            if q < 2:
                continue
            cost = sum(t[1] for t in terms)
            assert cost >= (q - 1) * n
            if best[q] is None or cost < best[q]:
                best[q] = cost
                total[q] = F(0)
            if cost == best[q]:
                coeff = F(parity)
                for term in terms:
                    coeff *= term[2]
                total[q] += coeff
    p, q = n - cut, cut + 1
    two_by_two = moment(p, 0) * moment(1, q) - moment(1, 0) * moment(p, q)
    assert best[2] == n and abs(total[2]) == abs(two_by_two) / 16
    return {"n": n, "missing_projected_link": cut, "valuation_lower_bounds_for_q_ge_2": best[2:],
            "cut_d2_coefficient_divided_by_uncut_link_product": str(total[2]),
            "unsigned_2x2_minor_divided_by_16": str(abs(two_by_two) / 16)}


def gaussian_product(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[1] * b[0] + a[0] * b[1])


def four_site_fourier(T, mu, eta, left, right):
    clock = [F(x, 12) for x in (1, 3, 4, 3, 1)]
    M = [[(F(0), F(0)) for _ in range(4)] for _ in range(4)]
    for i in range(4):
        M[i][i] = (mu + eta * sum(clock[i + 1:]), F(0))
        if i < 3:
            ell, r = sum(clock[i + 2:]), sum(clock[:i + 1])
            re, im = [a * ell + b * r for a, b in zip(left, right)]
            M[i][i + 1], M[i + 1][i] = (re, im), (re, -im)
    coefficients = [[F(0), F(0)] for _ in range(9)]
    for perm in permutations(range(4)):
        parity = (-1) ** sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4))
        for exponents in product((-1, 0, 1), repeat=4):
            value = (F(parity), F(0))
            for i, (j, exponent) in enumerate(zip(perm, exponents)):
                entry = {0: M[i][j], 1: (T[i][j], F(0)), -1: (T[j][i], F(0))}[exponent]
                value = gaussian_product(value, entry)
            coeff = coefficients[sum(exponents) + 4]
            coeff[0] += value[0]
            coeff[1] += value[1]
    assert coefficients[8] == [det(T), 0]
    for i in range(5):
        assert coefficients[4-i] == [coefficients[4+i][0], -coefficients[4+i][1]]
    return coefficients[4:]


def n4_harmonics(T):
    data = json.loads((TEAM / "inputs/n4_initial.json").read_text())["physical_controls"]
    mu, eta = F(data["mu"]), F(data["eta"])
    left = tuple(F(data[k + "_kappaL"]) for k in ("Re", "Im"))
    right = tuple(F(data[k + "_kappaR"]) for k in ("Re", "Im"))
    scale = det(T)
    quotients = [[x / scale for x in c] for c in four_site_fourier(T, mu, eta, left, right)]
    peer = json.loads((TEAM / "n4_harmonics.json").read_text())
    assert quotients == [[F(v) for v in row] for row in peer["coefficients_divided_by_det_T"]]
    # Bound a square root above using integer bisection on a fixed grid.
    upper = abs(quotients[0][0])
    denom = 10**12
    for re, im in quotients[1:4]:
        sq = (re * re + im * im) * denom**2
        upper += 2 * F(isqrt(sq.numerator // sq.denominator) + 1, denom)
    assert upper < F(191, 100)
    return {"all_harmonics_equal_manager": True, "det_T": str(scale),
            "lower_harmonics_norm_sum_upper": str(upper), "upper_decimal": float(upper),
            "alternating_signs_at_pi_over_four": [1, -1] * 4}


def finite_chiral_cut(T):
    """Independent arithmetic on the researcher's specified n=4 finite tuple."""
    scale = F(1, 262144)
    transfer = [[v / scale for v in row] for row in T]
    d = four_site_fourier(transfer, F("-5.6731194967"), F("6.1900305241"),
                          (F(1), F(0)), (F(-8), F("4.6e-9")))

    def circle(t):
        return ((1 - t*t)/(1 + t*t), 2*t/(1 + t*t))

    def tangent_entry(t):
        z = circle(t)
        value = d[0][0]
        power = (F(1), F(0))
        for term in d[1:]:
            power = gaussian_product(z, power)
            value += 2 * gaussian_product(power, term)[0]
        return (1 + t*t)**4 * value

    p = arith_poly([(t, tangent_entry(t)) for t in map(F, range(-4, 5))])
    assert p[-1]
    radius = 1 + max(abs(x / p[-1]) for x in p[:-1])
    assert sturm(p, -radius, radius) == 4

    def at(t):
        return sum(c * t**i for i, c in enumerate(p))

    roots = []
    points = []
    for lo, hi in [(F(-3), F(-2)), (F(-1, 2), F(-1, 4)),
                   (F(1, 4), F(1, 2)), (F(2), F(3))]:
        assert at(lo) * at(hi) < 0
        for _ in range(42):
            mid = (lo + hi) / 2
            if at(lo) * at(mid) < 0:
                hi = mid
            else:
                lo = mid
        dp = [i * x for i, x in enumerate(p) if i]
        interval = (F(0), F(0))
        for c in reversed(dp):
            extremal = [a * b + c for a in interval for b in (lo, hi)]
            interval = (min(extremal), max(extremal))
        assert interval[0] * interval[1] > 0
        roots.append([str(lo), str(hi)])
        points.append((circle((hi + lo)/2), hi - lo))
    pairs = [(gaussian_product(x, y), dx + dy)
             for (x, dx), (y, dy) in combinations_with_replacement(points, 2)]
    margins = []
    for (x, dx), (y, dy) in combinations(pairs, 2):
        sq = 10**24 * sum((a-b)**2 for a, b in zip(x, y))
        margins.append(F(isqrt(sq.numerator // sq.denominator), 10**12) - dx - dy)
    assert min(margins) > F(1, 1000)
    return {"n": 4, "mass": "8", "walk": "1", "microscopic_scale_relative_to_W": str(scale),
            "physical_control_order": ["mu", "eta", "Re_kappa_L", "Im_kappa_L", "Re_kappa_R", "Im_kappa_R"],
            "controls_in_normalized_units": ["-5.6731194967", "6.1900305241", "1", "0", "-8", "4.6e-9"],
            "all_four_tangent_boxes": roots, "tangent_derivative_excludes_zero_in_each_box": True,
            "root_at_k_pi": False, "all_ten_pair_products_distinct": True,
            "minimum_pair_chord_lower_bound": str(min(margins)), "chord_lower_decimal": float(min(margins))}


def main():
    sys.path.insert(0, str(TEAM))
    from path_transfer import full_gram

    examples = []
    harmonic = chiral_cut = None
    fixtures = {2: REPO / "contrib/unbounded_smaller_d_20261128/compression_rules/exact_seed7.json",
                3: REPO / "contrib/unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json"}
    for n, mass, hop in [(i, F(a), F(1)) for i in range(1, 6) for a in (2, 8)] + [(4, F(3), F(7, 5))]:
        extended = literal_grid(n, mass, hop)
        G = full_gram(n, mass, hop)
        assert all(-x == G[n - i][j] for i, row in enumerate(extended) for j, x in enumerate(row))
        factor(G)
        T = [row[:n] for row in extended[:n]]
        check = zero_field(T)
        assert abs(check["inertia_at_zero"][0] - check["inertia_at_zero"][1]) <= 2
        if mass == 8:
            assert check["open_interval_cosine_roots"] == n % 2
            assert check["simple_root_at_half_pi"] == bool(n % 2)
        old = None
        if mass == 2 and n in fixtures:
            old = json.loads(fixtures[n].read_text())["T"] == [[str(x) for x in row] for row in T]
            assert old
        if n == 4 and mass == 2:
            harmonic = n4_harmonics(T)
        if n == 4 and mass == 8:
            chiral_cut = finite_chiral_cut(T)
        examples.append({"n": n, "mass": str(mass), "walk": str(hop),
                         "extended_companion_gram_equal": True, "gram_positive_definite": True,
                         "prior_active_transfer_equal": old, **check})
    output = {"method": "Independent square-grid rational LDL solve at physical source (n,0), including virtual extended row/column. Physical active i,j<n.",
              "direct_grid": examples,
              "cut_valuations": [cut_valuations(n, c) for n in (3, 4, 5) for c in range(n-1)],
              "finite_n4_witness": harmonic, "finite_n4_high_mass_cut": chiral_cut,
              "comparison_source_sha256": hashlib.sha256((TEAM / "path_transfer.py").read_bytes()).hexdigest()}
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
