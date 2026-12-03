"""Check recorded floating search endpoints as exact decimal physical inputs."""
import argparse
from collections import Counter
from decimal import Decimal
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "certificate"))
from certify import certify, ctx
from harmonic_test import harmonic_test


def check(data):
    ctx.prec = 512
    histogram, by_mass = Counter(), Counter()
    smallest, closest = None, None
    for r in data["hits"]:
        mu, eta, l, rr, u, v = map(str, r["controls_mu_eta_reL_reR_imL_imR"])
        literal = dict(n=7, mass=str(r["mass"]), mu=mu, eta=eta,
                       kappaL=[l,u], kappaR=[rr,v])
        violations = harmonic_test(literal)
        if not violations:
            raise ArithmeticError(f"candidate survived the necessary tests: {literal}")
        largest = max(Decimal(a["observed_over_necessary_ceiling_lower_bound"])
                      for a in violations)
        if smallest is None or largest < smallest:
            smallest, closest = largest, literal
        root = certify(literal,96)
        histogram[root["real_fermi_points"]] += 1
        by_mass[r["mass"]] += 1
    return dict(precision_bits=ctx.prec, literals_checked=len(data["hits"]),
                by_mass=dict(sorted(by_mass.items())), crossing_counts=dict(sorted(histogram.items())),
                minimum_over_samples_of_largest_harmonic_violation_lower_bound=(
                    str(smallest) if smallest is not None else None),
                sample_attaining_reported_lower_bound=closest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("samples",type=Path)
    p.add_argument("--output",type=Path,required=True)
    args = p.parse_args()
    report = check(json.loads(args.samples.read_text(), parse_float=str))
    args.output.write_text(json.dumps(report,indent=2)+"\n")
