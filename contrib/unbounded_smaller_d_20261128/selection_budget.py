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
    n3 = json.loads((base / "independent_audit/audit_n3_controls.json").read_text())
    c3 = n3["physical_controls"]
    b3 = 4
    nu3 = 2 - (delta(b3) + delta(b3 - 1)) / 2
    density3 = lambda k: (nu3 - 2 + a(k)) / k
    gamma3 = min(density3(b3 - 1) - density3(b3),
                 density3(b3 + 1) - density3(b3), -density3(b3))
    kappa_l = math.hypot(c3["kappaL"]["real"], c3["kappaL"]["imag"])
    kappa_r = math.hypot(c3["kappaR"]["real"], c3["kappaR"]["imag"])
    c_bg3 = max(abs(c3["mu"]), abs(c3["mu"] + c3["eta"])) + max(kappa_l, kappa_r)
    out["n3_same_support_six_control_seed"] = {
        "b_star": b3, "nu": nu3, "density": density3(b3), "density_gap": gamma3,
        "Delta": 2 - 2 * math.cos(math.pi / 5),
        "background_norm_per_site_over_abs_t_bg": c_bg3,
        "sufficient_abs_t_bg_upper_bound_strict": gamma3 / (2 * c_bg3),
        "required_ring_lengths": "multiples of 4",
        "condition_on_conversion": "abs(g) < Delta",
        "extra_WR1_projector": False,
        "nonzero_port_selection": "not established",
    }
    target = base / "selection_budget.json"
    target.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
