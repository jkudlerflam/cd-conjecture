"""Small scalar diagnostic for SELECTION.md; standard library only."""
from pathlib import Path
from fractions import Fraction
import json
import math


def main():
    base = Path(__file__).resolve().parent
    seed = json.loads((base / "compression_rules/exact_seed7.json").read_text())
    control = seed["physical_controls_decimal"]
    b = 3
    a = lambda k: 2 * (1 - math.cos(math.pi / (k + 1)))
    delta = lambda k: (k + 1) * a(k) - k * a(k + 1)
    nu = 2 - (delta(b) + delta(b - 1)) / 2
    density = lambda k: (nu - 2 + a(k)) / k
    gamma = min(density(b - 1) - density(b), density(b + 1) - density(b), -density(b))
    imag_onsite = float(Fraction(seed["chiral_certificate"]["delta"]))
    # At n=2 the common swap projection has coefficient 1/2.
    kappa_abs = math.hypot(control["kappa"], 2 * imag_onsite)
    u_l, u_r = control["mu"] + control["eta"], control["mu"]
    c_bg = max(abs(u_l), abs(u_r)) + kappa_abs
    out = {
        "scope": "zero-port selection only; floating diagnostic of analytic inequalities",
        "b_star": b, "nu": nu, "density": density(b), "density_gap": gamma,
        "Delta": 2 - math.sqrt(2), "condition_on_conversion": "abs(g) < Delta",
        "background_coefficients": {"u_L": u_l, "u_R": u_r,
                                    "swap_real": control["kappa"], "swap_imag_abs": 2 * imag_onsite},
        "background_norm_per_site_over_abs_t_bg": c_bg,
        "sufficient_abs_t_bg_upper_bound_strict": gamma / (2 * c_bg),
        "required_ring_lengths": "multiples of 3",
        "nonzero_port_selection": "not established",
    }
    target = base / "selection_budget.json"
    target.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
