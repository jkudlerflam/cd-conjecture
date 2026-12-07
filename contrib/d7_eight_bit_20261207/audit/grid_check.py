"""Full-grid interval check including signed physical slopes, bands and sector."""
import argparse
import json
from pathlib import Path
import sys

from flint import acb, arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
CHECKER = HERE.parents[1] / "d7_seven_bit_retuning_20261203" / "certificate"
sys.path.insert(0, str(CHECKER))
import certify as grid


def physical_member(data, conversion, port):
    n = data["n"]
    if n not in (7, 8):
        raise ValueError("this selector uses specific head potentials at seven and eight bits")
    b = n + 1
    nu = fmpq(5, 3) if n == 7 else fmpq(12, 7)
    g, lam = map(grid.literal, (conversion, port))
    mu, eta = (grid.literal(data[key]) for key in ("mu", "eta"))
    swaps = [acb(*map(grid.literal, data[key])) for key in ("kappaL", "kappaR")]
    phi = arb.pi() / (b + 1)
    delta = grid.literal(data["mass"]) - 2 * phi.cos()
    if not g > 0 or not lam > 0 or not delta > g:
        raise ValueError("the stated selector needs positive couplings and Delta > g")
    tau = lam**2 * g**2 * (2 * phi.sin()**2 / (b + 1))**2

    def single_cell(length):
        return arb(nu) - 2 * (arb.pi() / (length + 1)).cos()

    e = single_cell(b) / b
    left, right = (single_cell(length) - length * e for length in (b - 1, b + 1))
    sigma = min(left.lower(), right.lower(), (-e).lower())
    gamma = min((left / (b - 1)).lower(), (right / (b + 1)).lower(), (-e).lower())
    epsilon = tau * (max(abs(mu).upper(), abs(mu + eta).upper()) +
                     max(abs(v).upper() for v in swaps))
    margin = sigma * (1 - epsilon / gamma) - 2 * arb(2).sqrt() * lam
    if not (gamma > epsilon and sigma > 0 and margin > 0):
        raise ArithmeticError("finite-ring length comparison unresolved")

    fields = [mu, mu + eta]
    units = [abs(x) for x in fields + swaps if not x.is_zero()]
    weak = [abs(x) for x in fields if not x.is_zero()]
    quadratures = [abs(x) for z in swaps for x in (z.real, z.imag) if not x.is_zero()]
    weak += quadratures
    literal = [arb(1), g, lam, arb(nu), nu + delta] + [tau * x for x in weak]

    def ratio(values):
        if not values:
            return None
        lo = max(x.lower() for x in values) / min(x.upper() for x in values)
        hi = max(x.upper() for x in values) / min(x.lower() for x in values)
        return lo.union(hi).str(18)

    return {"physical_states": 7, "cell_sites": b, "nu": str(nu), "delta": delta.str(20),
            "g": conversion, "lambda": port, "tau": tau.str(20), "illegal_pair_penalty": "0",
            "literal_complex_transition_supports": 9 + sum(not z.is_zero() for z in swaps),
            "real_hermitian_offdiagonal_generators": 9 + len(quadratures),
            "onsite_projectors_zero_data_reference": 3 + sum(not x.is_zero() for x in fields),
            "weak_complex_magnitude_ratio": ratio(units), "weak_real_quadrature_ratio": ratio(weak),
            "all_real_generator_coefficient_ratio": ratio(literal),
            "isolated_length_sigma_lower": grid.lower_decimal(sigma),
            "isolated_length_gamma_lower": grid.lower_decimal(gamma),
            "margin_per_wrong_cell_lower": grid.lower_decimal(margin),
            "eligible_ring_lengths": f"positive multiples of {b}"}


def check(data, root_bits, conversion, port):
    result = grid.certify(data, root_bits)
    onsite, hopping = grid.physical_matrices(data)
    _, _, matrices, start, end = grid.chart(onsite, hopping)
    roots, _ = grid.real_roots(grid.determinant_polynomial(matrices, start, end), root_bits)
    variations = lambda seq: sum(a != b for a, b in zip(seq, seq[1:]))
    for q, point in zip(roots, result["points_in_increasing_chart_momentum"], strict=True):
        cp = grid.matrix_at(matrices, q).charpoly()
        # At the root divide by the single zero eigenvalue. The rest are real.
        terms = [(j, grid.real_value(cp[j])) for j in range(1, len(cp))]
        signs = [(j, grid.sign(c)) for j, c in terms if not c.is_zero()]
        if not all(s for _, s in signs):
            raise ArithmeticError("unresolved characteristic coefficient at this bracket precision")
        positive = variations([s for _, s in signs])
        negative = variations([(-1)**j * s for j, s in signs])
        if negative + positive != data["n"] - 1:
            raise ArithmeticError("inertia unresolved at the isolated root")
        point["negative_zero_positive"] = [negative, 1, positive]
    result["fixed_microscopic_example"] = physical_member(data, conversion, port)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--bits", type=int, default=2304)
    parser.add_argument("--root-bits", type=int, default=950)
    parser.add_argument("--g", default="1e-6")
    parser.add_argument("--port", default="1e-6")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not 24 <= args.root_bits < args.bits - 32:
        parser.error("need 24 <= root bits < working bits minus 32")
    ctx.prec = args.bits
    report = check(json.loads(args.input.read_text()), args.root_bits, args.g, args.port)
    encoded = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
