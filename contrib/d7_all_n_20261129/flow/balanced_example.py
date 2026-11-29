"""A reciprocal n=6 middle-cut certificate in Q(sqrt(2)), standard library.

The input square-grid inverse is evaluated over Q. Interpolating the real
Fourier coefficients in a formal variable X and then substituting X=sqrt(2)
keeps the final sign and derivative inequalities exact.
"""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import json
import math

from verify_cut import decimal, fields, fourier, hopping, interpolation, onsite


def mul(left, right):
    a, b = left
    c, d = right
    return a * c + 2 * b * d, a * d + b * c


def profiles():
    numerators = [(2, -1), (2, 0), (2, 1), (4, 0), (2, 1), (2, 0), (2, -1)]
    gamma = [
        tuple(sum(F(x[j], 16) for x in numerators[i + 1:]) for j in range(2))
        for i in range(6)
    ]
    ratio = F(20, 7), F(5, 7)
    beta = []
    for (a, b), ell in zip(gamma, gamma[1:]):
        product = mul(ratio, (1 - a, -b))
        beta.append(tuple(x - y for x, y in zip(ell, product)))
    assert beta[1] == (0, 0)
    return gamma, beta, ratio


def residue_at_nodal_level(gamma, beta, eta):
    high = (eta * (gamma[0] + gamma[1])
            + ((eta * (gamma[0] - gamma[1]))**2 + 4 * beta[0]**2).sqrt()) / 2
    a, b, c = [high - eta * gamma[j] for j in (2, 3, 4)]
    det = a * b * c - a * beta[3]**2 - c * beta[2]**2
    return high, det


def dirichlet_seed(gamma, beta):
    left, right = D(-2), D(-1)
    _, value = residue_at_nodal_level(gamma, beta, left)
    assert value * residue_at_nodal_level(gamma, beta, right)[1] < 0
    for _ in range(200):
        middle = (left + right) / 2
        _, current = residue_at_nodal_level(gamma, beta, middle)
        if value * current > 0:
            left = middle
        else:
            right = middle
    eta = (left + right) / 2
    high, _ = residue_at_nodal_level(gamma, beta, eta)
    return -high, eta


def exact_fourier(transfer, gamma, beta, mu, eta):
    # det is of degree at most 6 in X, because every onsite matrix entry is
    # affine in X after reducing the physical profiles modulo X^2-2.
    n = len(transfer)
    interpolant = interpolation(n, F)
    samples = list(range(-3, 4))
    coefficients = [[F(0), F(0)] for _ in range(n + 1)]
    for sample in samples:
        actual_gamma = [a + sample * b for a, b in gamma]
        actual_beta = [a + sample * b for a, b in beta]
        matrix = onsite(actual_gamma, actual_beta, mu + eta * actual_gamma[0], eta)
        transformed = fourier(transfer, matrix, interpolant)
        weight = F(1), F(0)
        for other in samples:
            if other != sample:
                denominator = sample - other
                weight = mul(weight, (F(-other, denominator), F(1, denominator)))
        for coef, value in zip(coefficients, transformed):
            coef[0] += weight[0] * value
            coef[1] += weight[1] * value
    return coefficients


def certify_four(coefficients):
    scale = 10**120
    root_floor = math.isqrt(2 * scale**2)
    lo, hi = F(root_floor, scale), F(root_floor + 1, scale)
    assert lo**2 < 2 < hi**2
    bounds = [sorted((a + b * lo, a + b * hi)) for a, b in coefficients]
    max_abs = [max(abs(x) for x in ab) for ab in bounds]
    assert bounds[2][0] * bounds[2][1] > 0
    d2 = min(abs(x) for x in bounds[2])
    remainder = max_abs[0] + 2 * sum(x for j, x in enumerate(max_abs[1:], 1) if j != 2)
    derivative = 2 * sum(j * x for j, x in enumerate(max_abs[1:], 1) if j != 2)
    assert remainder < F(51, 10000) * d2
    assert derivative < F(638, 10**9) * 2 * d2
    return d2, remainder, derivative


def main():
    physical_gamma, physical_beta, ratio = profiles()
    mass = 8
    transfer, scale = hopping(6, mass)
    with localcontext() as ctx:
        ctx.prec = 100
        root = D(2).sqrt()

        def dec_pair(pair):
            return decimal(pair[0]) + decimal(pair[1]) * root

        gamma = list(map(dec_pair, physical_gamma))
        beta = list(map(dec_pair, physical_beta))
        initial_mu, initial_eta = dirichlet_seed(gamma, beta)
        tau, eta, proposed_modes, iterations = fields(
            gamma, beta, [[decimal(x) for x in row] for row in transfer], initial_eta,
            initial_tau=initial_mu + initial_eta * gamma[0],
        )
        mu = tau - eta * gamma[0]
        # Rational decimal fields, exact irrational swap ratio and untouched cut.
        physical_mu, physical_eta = (F(x.quantize(D("1e-14"))) for x in (mu, eta))
        exact_modes = exact_fourier(transfer, physical_gamma, physical_beta,
                                    physical_mu, physical_eta)
        d2, remainder, derivative = certify_four(exact_modes)
        findings = {
            "n": 6, "c": 1, "walk": 1, "mass": mass, "b_a": str(scale),
            "kappa_L": "1", "kappa_R": "-(20+5 sqrt(2))/7",
            "absolute_swap_ratio_approx": str(dec_pair(ratio)),
            "mu": str(physical_mu), "eta": str(physical_eta),
            "physical_control_unit": "W/262144",
            "nodal_mu_at_u_0_approx": str(initial_mu),
            "nodal_eta_at_u_0_approx": str(initial_eta),
            "nodal_slope_separation_lower_bound": "(2+sqrt(2))/16",
            "Newton_iterations": iterations,
            "fitted_Laurent_modes_before_decimal_rounding": [str(x) for x in proposed_modes],
            "four_simple_roots_exact_test": {
                "arithmetic": "rational interpolation reduced modulo X^2-2 with 120-decimal sqrt enclosure",
                "d2_nonzero_abs_lower_decimal": float(d2),
                "all_other_harmonics_norm_over_abs_d2_upper": float(remainder / d2),
                "their_derivative_norm_over_2abs_d2_upper": float(derivative / (2 * d2)),
            },
            "scope": "four simple reciprocal leading roots; this finite check retains the opposite-pair resonance",
        }
        print(json.dumps(findings, indent=2))


if __name__ == "__main__":
    main()
