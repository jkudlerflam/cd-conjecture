"""Independent high-precision, finite-g n=4 zero/one-payload port check."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import time

import mpmath as mp
from pfaffian_band import band_audit, physical_matrices
from spectral_audit import port, mpfrac


def one_body(n, mass, g, digits):
    with mp.workdps(digits):
        coupling = mp.mpf(g)
        resolvent, payload, checks = port(n, mpfrac(mass), coupling, 1)
        which = {bits: i for i, bits in enumerate(payload)}
        singles = [which[tuple(int(i == j) for j in range(2*n))] for i in range(2*n)]
        vacuum = resolvent[which[(0,)*(2*n)], which[(0,)*(2*n)]]
        # The removed g=0 port energy is proportional to the identity and hence
        # cancels in every vacuum-normal-ordered one-body matrix element.
        h = [[(resolvent[a, b]-int(a == b)*vacuum)/coupling**2 for b in singles] for a in singles]
        for key in ["cell_eigen_residual", "cell_gram_error", "two_branch_source_gram_error"]:
            assert checks[key] < 10**(-digits+6)
        return [[F(mp.nstr(x, digits-7)) for x in row] for row in h], checks


def compare(candidate, g, high, low):
    n = 4
    mass = F(candidate["carrier_mass"])
    h, checks = one_body(n, mass, g, high)
    hlow, lower_checks = one_body(n, mass, g, low)
    discrepancy = max(abs(x-y) for hr, lr in zip(h, hlow) for x, y in zip(hr, lr))
    mr, mi, t_lead = physical_matrices(candidate)
    t = [[h[i][n+j] for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(n):
            mr[i][j] += h[i][j]+h[n+i][n+j]
    result = band_audit(mr, mi, t)
    return dict(g=g, digits=high, repeat_digits=low, low_occupation_payloads=2*n+1,
                nonzero_global_charges=[0, 2], finite_g_spectral_checks=checks,
                lower_precision_checks=lower_checks, entry_precision_drift=float(discrepancy),
                max_hopping_change=float(max(abs(a-b) for x,y in zip(t, t_lead) for a,b in zip(x,y))),
                rounded_input_significant_digits=high-7,
                scope="Sturm and root boxes exact for rounded spectral coefficients; comparison with series certificate is independent numerical evidence",
                result=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--g", nargs="+", default=[".000001", ".00001", ".0001"])
    parser.add_argument("--digits", type=int, default=50)
    parser.add_argument("--repeat-digits", type=int, default=38)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    start = time.monotonic()
    candidate = json.loads(args.candidate.read_text())
    rows = [compare(candidate, g, args.digits, args.repeat_digits) for g in args.g]
    result = dict(scope="Order lambda^2 in the even-active two-cell port, finite g, vacuum one-body sector",
                  normalized_units="tau=lambda^2*g^2/144; cell momentum",
                  source_candidate=candidate["physical_controls"], mpmath=mp.__version__, rows=rows,
                  elapsed_seconds=time.monotonic()-start)
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(dict(roots={x["g"]:x["result"]["root_count"] for x in rows},
                          seconds=result["elapsed_seconds"])), flush=True)
