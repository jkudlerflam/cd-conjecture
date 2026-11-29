"""Exact all-g-orders check of one specified common field shift at n=4."""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json

import rational_conversion as rc


def interval_eval(coefficients, q):
    lower = upper = F(0)
    for a, b in reversed(coefficients):
        products = [x*y for x in (lower, upper) for y in q]
        lower, upper = min(products)+a, max(products)+b
    return lower, upper


def physical_slopes(m, coeffs, g):
    n, gap, order = len(m), F(1, 2), len(coeffs)
    assert 0 < g < gap/2
    p, den, bound, pieces = rc.matrix_data(n, m, coeffs, g)
    tail = 2*g**(2*order)*(2/gap)**(2*order+2)/(gap-2*g)
    p_error = (bound+12*tail)**n-bound**n
    q_error = n*((bound+12*tail)**(n-1)-bound**(n-1))
    boxes, _ = rc.certify_intervals(p, p_error*den**n, rc.root_boxes(p), radius=F(1, 10**12))
    # If D=(1+q²)H(k) and det D vanishes, d eps/dk=(det D)'/(2 tr adj D).
    # Q, the trace of adj(D), is the sum of n principal (n-1)-minors.
    tr = [0]*(2*n-1)
    for j in range(n):
        minor = [[pieces[a][b] for b in range(n) if b != j] for a in range(n) if a != j]
        tr = [a+b for a, b in zip(tr, rc.pdet(minor))]
    pprime = [(j*(F(v, den**n)-p_error), j*(F(v, den**n)+p_error))
              for j, v in enumerate(p) if j]
    qcoeff = [(F(v, den**(n-1))-q_error, F(v, den**(n-1))+q_error) for v in tr]
    values = []
    scale = 10**24
    for interval in boxes:
        num = interval_eval(pprime, interval)
        denom = interval_eval(qcoeff, interval)
        assert num[0]*num[1] > 0 and denom[0]*denom[1] > 0
        candidates = [x/(2*y) for x in num for y in denom]
        lo = F((min(candidates)*scale).__floor__(), scale)
        hi = F((max(candidates)*scale).__ceil__(), scale)
        values.append((lo, hi))
    slow = (min(min(map(abs, v)) for v in values), min(max(map(abs, v)) for v in values))
    return dict(signed_intervals=[[str(a), str(b)] for a, b in values],
                slowest_absolute_interval=list(map(str, slow)),
                slowest_absolute_decimal=[float(v) for v in slow],
                units="t0 per radian of cell momentum; multiply by five for site-coordinate velocity",
                method="Rational interval for the determinant derivative and trace adjugate "
                       "over the true finite-g root boxes, with coefficient errors bounded by Cauchy.")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    seed = json.loads(args.source.read_text())
    original_path = rc.ROOT / seed["source"]
    original = json.loads(original_path.read_text())
    n = seed["n"]
    assert n == original["n"] == 4
    assert seed["carrier_mass"] == original["carrier_mass"] == "2"
    assert seed["state_order"] == original["state_order"]
    assert seed["weak_unit"] == original["weak_unit"]
    g = F(seed["g"])
    delta = F(seed["normalized_mu_increment"])
    assert delta == g**2/100 and F(seed["physical_controls"]["mu"])-F(original["physical_controls"]["mu"]) == delta
    assert all(F(v) == F(original["physical_controls"][key])
               for key, v in seed["physical_controls"].items() if key != "mu")
    coeff = rc.Carrier(n).coefficients(6)
    m0 = rc.onsite_from_seed(n, original)
    m = rc.onsite_from_seed(n, seed)
    assert all(m[i][j] == rc.cadd(m0[i][j], (delta*int(i == j), 0))
               for i in range(n) for j in range(n))
    nominal = rc.diag(n, coeff, m0, g, F(1, 2))
    shifted = rc.diag(n, coeff, m, g, F(1, 2))
    out = dict(n=n, physical_d=7, g=str(g), normalized_mu_shift=str(delta),
               source_sha256=hashlib.sha256(args.source.read_bytes()).hexdigest(),
               original_sha256=hashlib.sha256(original_path.read_bytes()).hexdigest(),
               exact_other_controls_unchanged=True, original=nominal, retuned=shifted,
               certified_retuned_slopes=physical_slopes(m, coeff, g),
               scope="Full phase/root count for the one-body part of the finite-g order-lambda² "
                     "coefficient. Nonquadratic terms are identical between these two controls "
                     "at this port order. All angles and slopes listed outside interval bounds "
                     "refer to the high-accuracy rational truncation.")
    args.output.write_text(json.dumps(out, indent=2)+"\n")
    print("original", nominal["certified_real_root_count"], "retuned", shifted["certified_real_root_count"],
          "pair chord >", shifted["minimum_pair_chord_lower_decimal"],
          "slopes", shifted["eigenvalue_slopes_truncated_approx"], flush=True)


if __name__ == "__main__":
    main()
