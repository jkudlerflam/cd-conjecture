"""A finite conversion where four distinct one-body Fermi points are resonant.

Track a signed pair-phase difference through a narrow interval of g. Eight
or six fixed boxes exhaust the roots across that entire interval. Strict
pointwise endpoint signs then prove equality of the two pair products.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json

import rational_conversion as rc


def determinant(A):
    out = (0, 0)
    for p, sign in rc.det_perms(len(A)):
        v = (sign, 0)
        for i, j in enumerate(p):
            v = rc.cmul(v, A[i][j])
        out = rc.cadd(out, v)
    return out


def gap_lower_bound(pieces, den, q):
    """Exact inverse-norm bound with full complex absolute-value overestimates."""
    n = len(pieces)
    a, b = q.numerator, q.denominator
    abc = b*b, a*b, a*a
    mat = [[tuple(sum(c[k]*v for c, v in zip(entry, abc)) for k in (0, 1))
           for entry in row] for row in pieces]
    det = determinant(mat)
    assert det[1] == 0
    adj_rows = []
    for i in range(n):
        row = []
        for j in range(n):
            minor = [[mat[k][l] for l in range(n) if l != i] for k in range(n) if k != j]
            row.append(sum(abs(v) for v in determinant(minor)))
        adj_rows.append(sum(row))
    # H_approx(q)=mat/[den(a²+b²)]. Hermiticity implies ||adj mat||_2 <= ||adj mat||_inf.
    return F(abs(det[0]), den*(a*a+b*b)*max(adj_rows))


def phase_box(boxes, indices):
    value = (1, 0)
    error = F(0)
    for j, i in enumerate(indices):
        a, b = boxes[i]
        z = rc.unit((a+b)/2)
        value = rc.cmul(value, z if j < 2 else (z[0], -z[1]))
        nearest = min(abs(a), abs(b)) if a*b > 0 else 0
        error += (b-a)/(1+nearest**2)
    return value, error


def phase_at(n, m, coeffs, g, indices, gap, radius):
    p, den, pnorm, _ = rc.matrix_data(n, m, coeffs, g)
    boxes = rc.root_boxes(p)
    assert len(boxes) == 2*n
    if radius is not None:
        assert 2*abs(g) < gap
        order = len(coeffs)
        tail = 2*abs(g)**(2*order)*(2/gap)**(2*order+2)/(gap-2*abs(g))
        perr = (pnorm+12*tail)**n-pnorm**n
        boxes, _ = rc.certify_intervals(p, perr*den**n, boxes, radius=radius)
    value, error = phase_box(boxes, indices)
    assert value[0] > error and abs(value[1]) > error
    return value[1] > 0, boxes, (value, error)


def solve(n, starting, index, step):
    seed_path = rc.N3 if n == 3 else rc.N4
    seed = json.loads(seed_path.read_text())
    m = rc.onsite_from_seed(n, seed)
    carrier = rc.Carrier(n)
    coeffs = carrier.coefficients(7 if n == 3 else 6)
    gap = F(3, 4) if n == 3 else F(1, 2)
    lo, hi = starting
    first = phase_at(n, m, coeffs, lo, index, gap, None)[0]
    assert first != phase_at(n, m, coeffs, hi, index, gap, None)[0]
    # These bisections only select a short interval; every returned claim
    # is established again using rigorous bounds at its final endpoints.
    while hi-lo > step/10:
        mid = (lo+hi)/2
        if phase_at(n, m, coeffs, mid, index, gap, None)[0] == first:
            lo = mid
        else:
            hi = mid
    center = round((lo+hi)/(2*step))*step
    lo, hi = center-step, center+step
    assert 0 < lo < hi < gap/2
    endpoint_signs, phase_bounds = [], []
    for g in (lo, hi):
        sign, _, ((re, im), error) = phase_at(n, m, coeffs, g, index, gap, F(1, 10**12))
        endpoint_signs.append(sign)
        phase_bounds.append(dict(imag_lo=float(im-error), imag_hi=float(im+error),
                                 real_lo=float(re-error)))
    assert endpoint_signs[0] != endpoint_signs[1]
    p, den, _, pieces = rc.matrix_data(n, m, coeffs, lo)
    centers = [(a+b)/2 for a, b in rc.root_boxes(p)]
    radius = F(1, 1000)
    centers = [F(round(c*10**5), 10**5) for c in centers]
    fixed_boxes = [(c-radius, c+radius) for c in centers]
    assert all(b < x for (_, b), (x, _) in zip(fixed_boxes, fixed_boxes[1:]))
    assert all(rc.homogeneous(p, a)*rc.homogeneous(p, b) < 0 for a, b in fixed_boxes)
    e = 2*hi**(2*len(coeffs))*(2/gap)**(2*len(coeffs)+2)/(gap-2*hi)
    local_variation = sum((hi**(2*j)-lo**(2*j))*max(sum(map(abs, row)) for row in mat)
                          for j, mat in enumerate(coeffs) if j)
    bloch_variation = 2*(local_variation+e)
    gaps = [gap_lower_bound(pieces, den, q) for box in fixed_boxes for q in box]
    assert min(gaps) > bloch_variation
    (re, _), error = phase_box(fixed_boxes, index)
    assert re > error
    return dict(n=n, zero_based_sorted_root_indices=index,
                g_lo=str(lo), g_hi=str(hi), g_lo_decimal=float(lo), g_hi_decimal=float(hi),
                fixed_boxes_t=[[str(a), str(b)] for a, b in fixed_boxes],
                guaranteed_simple_roots_throughout=2*n, minimum_endpoint_eigengap_lower=float(min(gaps)),
                worst_bloch_variation_upper=float(bloch_variation), endpoint_phase_bounds=phase_bounds,
                uniform_relative_phase_real_lower=float(re-error),
                statement="For some g strictly inside the stated interval the products of the "
                          "first and last two distinct Fermi phases coincide. All roots stay "
                          "simple throughout. This concerns momenta of the finite-g order-lambda^2 "
                          "one-body part and does not establish a nonzero interaction or its RG flow.",
                controls_sha256=hashlib.sha256(seed_path.read_bytes()).hexdigest())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    n3 = solve(3, (F(".001"), F(".003")), (2, 5, 3, 4), F(1, 10**9))
    n4 = solve(4, (F(".00001"), F(".00003")), (1, 6, 3, 4), F(1, 10**12))
    args.output.write_text(json.dumps([n3, n4], indent=2)+"\n")
    for c in (n3, n4):
        print(c["n"], c["g_lo_decimal"], c["g_hi_decimal"], c["endpoint_phase_bounds"],
              "uniform endpoint gap", c["minimum_endpoint_eigengap_lower"],
              "variation", c["worst_bloch_variation_upper"], flush=True)


if __name__ == "__main__":
    main()
