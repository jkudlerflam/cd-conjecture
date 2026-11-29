"""Build the literal seven-state WR1 bond and check a sector-selection witness."""

import argparse
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bond import Bond, INDEX, matrix
from selector_checks import flat_selector


def literal_matrix(data, g, lam):
    n = int(data["n"])
    if n != 5:
        raise ValueError("This witness uses five bits per cell.")
    angle = math.pi / (n + 2)
    weight0 = 2 * math.sin(angle) ** 2 / (n + 2)
    tau = lam**2 * g**2 * weight0**2
    nu, sigma, gamma = flat_selector(n + 1)
    delta = float(data["mass"]) - 2 * math.cos(angle)
    mu, eta, zeta = (float(data[key]) for key in ("mu", "eta", "zeta"))
    left, right = (complex(*map(float, data[key])) for key in ("kappaL", "kappaR"))
    base = Bond(head_energy=nu, active_gap=delta, port_ab=-lam, port_ba=lam,
                conversion_right=g, field_l1=tau * (mu + eta), field_r1=tau * mu,
                swap_ll=tau * left, swap_rr=tau * right)
    h = matrix(base)
    index = 7 * INDEX["W"] + INDEX["R1"]
    h[index, index] += tau * zeta
    epsilon = tau * (max(abs(mu + eta), abs(mu)) + max(abs(left), abs(right)) + abs(zeta))
    cut = math.sqrt(2) * abs(lam)
    witness = dict(tau=tau, weight0=weight0, delta=delta, nu=nu, g=g, lam=lam,
                   sigma=sigma, gamma=gamma, epsilon=epsilon,
                   active_gap_after_conversion_lower=delta - abs(g),
                   selector_margin_lower=sigma * (1 - epsilon / gamma) - 2 * cut)
    return h, witness


def spread(values):
    moduli = [abs(x) for x in values if x]
    return max(moduli) / min(moduli)


def selector_bounds(data, g, lam):
    """Rational lower bounds for Delta-|g| and the compatible-ring cut margin."""
    f = Fraction
    sqrt2_lo, sqrt2_hi = f("1.4142135623"), f("1.4142135624")
    rho5_hi = f("1.7320508076")
    rho6_lo, rho6_hi = f("1.8019377358"), f("1.8019377359")
    rho7_hi = f("1.8477590651")
    assert sqrt2_lo**2 < 2 < sqrt2_hi**2 and rho5_hi**2 > 3
    assert rho7_hi**2 > 2 + sqrt2_hi
    # 2 cos(pi/7) is the largest root of this cubic, increasing on [1.8,2].
    def cubic(x):
        return x**3 - x**2 - 2*x + 1
    assert cubic(rho6_lo) < 0 < cubic(rho6_hi) and rho6_lo > f("1.8")
    sigma_lo = (2*rho6_lo - rho5_hi - rho7_hi) / 2
    w0_hi = (4 - rho6_lo**2) / 14
    mu, eta, zeta = (f(data[key]) for key in ("mu", "eta", "zeta"))
    swaps = [sum(abs(f(v)) for v in data[key]) for key in ("kappaL", "kappaR")]
    eps_hi = (g*lam*w0_hi)**2 * (max(abs(mu + eta), abs(mu)) + max(swaps) + abs(zeta))
    # For a six-site cell gamma=sigma/7.
    margin_lo = sigma_lo - 7*eps_hi - 2*sqrt2_hi*abs(lam)
    gap_lo = f(data["mass"]) - rho6_hi - abs(g)
    assert eps_hi < sigma_lo/7 and margin_lo > 0 and gap_lo > 0
    return {"active_gap_after_conversion_lower": str(gap_lo),
            "selector_margin_lower": str(margin_lo),
            "epsilon_upper": str(eps_hi), "sigma_lower": str(sigma_lo)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--g", required=True, type=Fraction)
    parser.add_argument("--lam", required=True, type=Fraction)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(args.input.read_text())
    h, witness = literal_matrix(data, float(args.g), float(args.lam))
    assert h.shape == (49, 49) and np.array_equal(h, h.conj().T)
    assert witness["epsilon"] < witness["gamma"]
    assert min(witness[key] for key in ("active_gap_after_conversion_lower", "selector_margin_lower")) > 0
    mu, eta, zeta = (float(data[key]) for key in ("mu", "eta", "zeta"))
    left, right = (complex(*map(float, data[key])) for key in ("kappaL", "kappaR"))
    weak = [mu + eta, mu, left, right, zeta]
    weak_quadratures = [part for z in weak for part in (z.real, z.imag)]
    tau, nu, delta = (witness[key] for key in ("tau", "nu", "delta"))
    # Literal onsite projectors use zero energy on L0 and R0.
    strong = [1, witness["g"], witness["lam"], nu, nu + delta]
    witness.update(
        check="Hermitian 49x49 and positive selection inequalities",
        input_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(),
        weak_modulus_spread=spread(weak),
        literal_normalized_nonzero_weak_quadrature_spread=spread(weak_quadratures),
        full_modulus_spread=spread(strong + [tau * z for z in weak]),
        full_real_quadrature_spread=spread(strong + [tau * v for v in weak_quadratures]),
        rational_selection_bounds=selector_bounds(data, args.g, args.lam),
    )
    args.output.write_text(json.dumps(witness, indent=2) + "\n")


if __name__ == "__main__":
    main()
