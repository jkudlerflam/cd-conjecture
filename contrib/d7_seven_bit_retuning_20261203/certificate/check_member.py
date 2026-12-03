"""Ordered band of every crossing and a fixed nonzero-port sector-selector example."""
import argparse
import json
from pathlib import Path

from flint import acb, arb, ctx, fmpq

from certify import (chart, determinant_polynomial, literal, lower_decimal, matrix_at,
                     physical_matrices, real_roots, real_value, sign)


def ordered_bands(data):
    n = data["n"]
    onsite, transfer = physical_matrices(data)
    _, _, matrices, zero, infinity = chart(onsite, transfer)
    roots, _ = real_roots(determinant_polynomial(matrices, zero, infinity), 144)
    records = []
    for q in roots:
        # At the enclosed root, division of the characteristic polynomial
        # by its known zero eigenvalue leaves the coefficients c1 through cn.
        cp = matrix_at(matrices, q).charpoly()
        values = [real_value(cp[j]) for j in range(1, n + 1)]
        if not sign(values[0]):
            raise ArithmeticError("unresolved zero eigenvalue multiplicity")
        signs = [(j, sign(c)) for j, c in enumerate(values) if not c.is_zero()]
        if not all(s for _, s in signs):
            raise ArithmeticError("unresolved characteristic coefficient sign")
        pos = [s for _, s in signs]
        neg = [s*(-1)**j for j, s in signs]
        variations = lambda seq: sum(a != b for a, b in zip(seq, seq[1:]))
        positive, negative = variations(pos), variations(neg)
        if positive + negative != n - 1:
            raise ArithmeticError("inertia undecided by the two Descartes bounds")
        records.append({"negative": negative, "zero": 1, "positive": positive})
    return records


def selector(data):
    if data["n"] != 7:
        raise ValueError("this illustrative selector uses eight-site cells")
    b = 8
    nu = arb(fmpq(5, 3))
    g = lam = arb(fmpq(1, 1000000))
    angle = arb.pi() / (b + 1)
    delta = literal(data["mass"]) - 2*angle.cos()
    if not delta > g:
        raise ArithmeticError("this illustrative conversion exceeds the active-head gap")
    w0 = 2*angle.sin()**2 / (b + 1)
    tau = lam**2 * g**2 * w0**2

    def bare(length):
        return nu - 2 * (arb.pi() / (length + 1)).cos()

    energy_density = bare(b) / b
    fminus, fplus = (bare(length) - length * energy_density for length in (b - 1, b + 1))
    sigma = min(v.lower() for v in (fminus, fplus, -energy_density))
    gamma = min(v.lower() for v in (fminus/(b - 1), fplus/(b + 1), -energy_density))
    mu, eta = literal(data["mu"]), literal(data["eta"])
    swaps = [acb(*map(literal, data[key])) for key in ("kappaL", "kappaR")]
    maximum_field = max(abs(v).upper() for v in (mu, mu + eta))
    maximum_swap = max(abs(v).upper() for v in swaps)
    epsilon = (tau * (maximum_field + maximum_swap)).upper()
    margin = sigma * (1 - epsilon/gamma) - 2*arb(2).sqrt()*lam
    if not (gamma > epsilon and sigma > 0 and margin > 0):
        raise ArithmeticError("nonzero-port sector comparison unresolved")
    return {"cell_sites": b, "nu": "5/3", "g": "0.000001", "lambda": "0.000001",
            "illegal_pair_penalty": "0", "delta": delta.str(15), "tau": tau.str(15),
            "epsilon_upper": epsilon.str(15), "sigma_lower": lower_decimal(sigma),
            "gamma_lower": lower_decimal(gamma), "margin_per_wrong_cell_lower": lower_decimal(margin)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = 768
    data = json.loads(args.input.read_text())
    report = {"physical_inputs": data, "working_precision_bits": ctx.prec,
              "crossing_inertias_in_increasing_chart_momentum": ordered_bands(data),
              "finite_ring_sector_comparison": selector(data)}
    encoded = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
