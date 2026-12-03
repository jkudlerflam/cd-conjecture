"""Maximum simple Fermi-point count over every real scalar field at fixed n, a.

Uses the exact physical hopping, rational interpolation, real-root isolation and
Sturm counts. Run with no arguments for the cases in the accompanying note, or
give cases such as 4:7/4 6:2. Requires SymPy (python-flint speeds up larger n).
"""

from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys

import sympy as sp


CONTRIB = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CONTRIB / "d7_all_n_20261129"))
from path_transfer import hopping_matrix


X, MU = sp.symbols("x mu")
DEFAULT_CASES = [*(f"{n}:2" for n in range(2, 9)), "4:7/4", "5:29/16", "6:37/20"]


def determinant_polynomial(n, mass):
    """Return a constant multiple of det(mu I + zT + Tᵀ/z) in x=z+1/z, mu."""
    transfer = sp.Matrix(hopping_matrix(n, mass))

    def at_z(z):
        # charpoly computes det(mu I - A).
        return (-(z * transfer + transfer.T / z)).charpoly(MU).as_poly()

    nodes = [sp.Integer(j) for j in range(1, n + 2)]
    abscissas = [z + 1 / z for z in nodes]
    data = [at_z(z) for z in nodes]
    basis = []
    for i, xi in enumerate(abscissas):
        others = abscissas[:i] + abscissas[i + 1:]
        basis.append(sp.Poly(sp.prod(X - t for t in others), X).mul_ground(
            1 / sp.prod(xi - t for t in others)))
    polynomial = sp.Poly(sum(part.as_expr() * values.as_expr()
                             for part, values in zip(basis, data)), X, MU)
    # Check an unused argument, the chemical-potential normalization, and the
    # absence of real fields at which the degree in x drops.
    assert polynomial.eval(X, sp.Rational(-5, 2)) == at_z(sp.Integer(-2))
    assert polynomial.coeff_monomial(MU**n) == 1
    assert polynomial.degree(X) == n and sp.Poly(polynomial.as_expr(), X).LC().is_Rational
    return polynomial.clear_denoms(convert=True)[1].primitive()[1]


def check(n, mass):
    polynomial = determinant_polynomial(n, mass)
    discriminant = sp.Poly(polynomial.discriminant(), MU)
    boundaries = (discriminant * polynomial.eval(X, -2) * polynomial.eval(X, 2)).sqf_part()
    assert not boundaries.is_zero
    roots = boundaries.intervals(sqf=True)
    # Intervals are exact ordered isolators. Endpoints of adjacent intervals
    # can coincide at a rational other than a root, which is a valid sample.
    fields = [roots[0][0] - 1]
    for left, right in zip(roots, roots[1:]):
        while left[1] == right[0] and boundaries.eval(left[1]) == 0:
            if left[0] != left[1]:
                left = boundaries.refine_root(*left, steps=2)
            if right[0] != right[1]:
                right = boundaries.refine_root(*right, steps=2)
        fields.append((left[1] + right[0]) / 2)
    fields += [roots[-1][1] + 1]
    counts = Counter()
    for field in fields:
        assert boundaries.eval(field) != 0
        section = polynomial.eval(MU, field)
        counts[2 * int(section.count_roots(-2, 2))] += 1
    return len(roots), counts


if __name__ == "__main__":
    for spec in sys.argv[1:] or DEFAULT_CASES:
        n_text, mass_text = spec.split(":")
        n, mass = int(n_text), Fraction(mass_text)
        critical, counts = check(n, mass)
        print(f"n={n} a={mass} critical_fields={critical} max={max(counts)} "
              f"intervals_by_count={dict(sorted(counts.items()))}", flush=True)
