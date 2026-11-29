"""Certify a nonzero vacuum-normal-ordered resonant quartic matrix element.

Include finite-g effects on both source kernels and the orthonormal Bloch
spinors. The two-cell coefficient is still at order lambda². Momentum
resonance is supplied by the separate quartet_collision.py certificate.
Uses only standard-library integer/Fraction arithmetic for the bounds.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
import json

import quartet_collision as qc
import rational_conversion as rc


def sqrt_bounds(square):
    scale = 10**32
    floor = F(isqrt(square.numerator*scale**2//square.denominator), scale)
    return floor, floor+F(1, scale)


def norm_inf(m):
    return max(sum(map(abs, row)) for row in m)


def csum(values):
    re = im = 0
    for x, y in values:
        re += x
        im += y
    return re, im


def squared_norm(vector):
    return sum(a*a+b*b for a, b in vector)


def h_integer(pieces, q):
    a, b = q.numerator, q.denominator
    coeff = b*b, a*b, a*a
    return [[tuple(sum(x[k]*t for x, t in zip(entry, coeff)) for k in (0, 1))
             for entry in row] for row in pieces]


def inertia_shift(mat, unit, value):
    """Number of eigenvalues below value via signs of nonzero LDL pivots."""
    n = len(mat)
    shifted = [[(F(x, unit)-(value if i == j else 0), F(y, unit))
                for j, (x, y) in enumerate(row)] for i, row in enumerate(mat)]
    minors = [F(1)]
    for k in range(1, n+1):
        det = qc.determinant([row[:k] for row in shifted[:k]])
        assert det[1] == 0 and det[0] != 0
        minors.append(det[0])
    return sum(a*b < 0 for a, b in zip(minors, minors[1:]))


def reference_spinor(mat, unit):
    """Round the longest adjugate column, then bound its residual exactly."""
    n = len(mat)
    columns = []
    for j in range(n):
        col = []
        for i in range(n):
            minor = [[mat[k][l] for l in range(n) if l != i] for k in range(n) if k != j]
            det = qc.determinant(minor)
            col.append(tuple((-1)**(i+j)*x for x in det))
        columns.append(col)
    raw = max(columns, key=squared_norm)
    length = isqrt(squared_norm(raw))
    assert length > 10**12
    precision = 10**17
    v = [tuple(F(round(F(x*precision, length)), precision) for x in entry) for entry in raw]
    lower, upper = sqrt_bounds(squared_norm(v))
    applied = [csum(rc.cmul(x, y) for x, y in zip(row, v)) for row in mat]
    residual = sqrt_bounds(squared_norm(applied))[1]/(unit*lower)
    return v, residual, lower, upper


def tail_bound(g, order, gap):
    assert 0 < g < gap/2
    return 2*g**(2*order)*(2/gap)**(2*order+2)/(gap-2*g)


def local_variation(mats, lo, mid, hi):
    return sum(max(mid**(2*j)-lo**(2*j), hi**(2*j)-mid**(2*j))*norm_inf(mat)
               for j, mat in enumerate(mats) if j)


def quartic_matrices(carrier, one_body, order=3):
    modes = 2*carrier.n
    pairs = list(combinations(range(modes), 2))
    masks = [(1 << i) | (1 << j) for i, j in pairs]
    quartic = []
    for h, vac, k2 in zip(one_body, carrier.kernels([0], order), carrier.kernels(masks, order)):
        k0 = vac[0][0]
        w = []
        for p, (i, j) in enumerate(pairs):
            row = []
            for q, (k, l) in enumerate(pairs):
                lift = h[i][k]*(j == l)-h[i][l]*(j == k)-h[j][k]*(i == l)+h[j][l]*(i == k)
                row.append(k2[p][q]-(k0 if p == q else 0)-lift)
            w.append(row)
        quartic.append(w)
    assert norm_inf(quartic[0]) == 0
    return pairs, quartic


def wedge(w1, w2, pairs):
    result = []
    for i, j in pairs:
        a = rc.cmul(w1[i], w2[j])
        b = rc.cmul(w1[j], w2[i])
        result.append((a[0]-b[0], a[1]-b[1]))
    return result


def verify(record):
    n = record["n"]
    lo, hi = F(record["g_lo"]), F(record["g_hi"])
    mid = (lo+hi)/2
    gap = F(3, 4) if n == 3 else F(1, 2)
    sigma = F(1, 100) if n == 3 else F(1, 25)
    carrier = rc.Carrier(n)
    coeff = carrier.coefficients(7 if n == 3 else 6)
    seed = json.loads((rc.N3 if n == 3 else rc.N4).read_text())
    p, den, _, pieces = rc.matrix_data(n, rc.onsite_from_seed(n, seed), coeff, mid)
    centers = [F(round((a+b)*10**15/2), 10**15) for a, b in rc.root_boxes(p)]
    assert len(centers) == 2*n
    radius = F(3, 10**5)
    t_boxes = [(c-radius, c+radius) for c in centers]
    assert all(b < a for (_, b), (a, _) in zip(t_boxes, t_boxes[1:]))
    assert all(rc.homogeneous(p, a)*rc.homogeneous(p, b) < 0 for a, b in t_boxes)
    variation = 2*(local_variation(coeff, lo, mid, hi)+tail_bound(hi, len(coeff), gap))
    min_endpoint = min(qc.gap_lower_bound(pieces, den, q) for box in t_boxes for q in box)
    assert min_endpoint > variation
    t = [[sum(mid**(2*r)*h[i][j+n] for r, h in enumerate(coeff))
          for j in range(n)] for i in range(n)]
    tnorm = max(norm_inf(t), norm_inf(zip(*t)))
    i, j, k, l = record["zero_based_sorted_root_indices"]
    wave, werr, spinor = {}, {}, []
    for b in (i, j, k, l):
        q = centers[b]
        phase = rc.unit(q)
        box = t_boxes[b]
        nearest = min(map(abs, box)) if box[0]*box[1] > 0 else 0
        phase_radius = 2*radius/(1+nearest**2)
        # Remainder and finite-g variation at common k, then vary k at fixed reference.
        perturb = variation+2*tnorm*phase_radius
        assert perturb < sigma
        mat = h_integer(pieces, q)
        unit = den*(q.numerator**2+q.denominator**2)
        assert inertia_shift(mat, unit, sigma)-inertia_shift(mat, unit, -sigma) == 1
        v, residual, lower_norm, upper_norm = reference_spinor(mat, unit)
        assert upper_norm < F(1001, 1000)
        # At the true root all other eigenvalues are separated by sigma-perturb.
        sin_angle = (residual+perturb)/(sigma-perturb)
        vec_error = F(3, 2)*sin_angle+max(abs(1-lower_norm), abs(upper_norm-1))
        wave[b] = v+[rc.cmul(phase, x) for x in v]
        werr[b] = F(3, 2)*vec_error+phase_radius*upper_norm
        spinor.append(dict(root=b, reference_unit_vector_residual_upper=float(residual),
                           wave_distance_upper=float(werr[b]), gap_at_actual_root_lower=float(sigma-perturb)))
    pairs, quartic = quartic_matrices(carrier, coeff)
    canonical = [[sum(mid**(2*r)*w[a][b] for r, w in enumerate(quartic))
                  for b in range(len(pairs))] for a in range(len(pairs))]
    # Nonquadratic error in the two-payload sector: ||E_2-E_vac|| <= e and
    # ||dGamma_2(E_1-E_vac)|| <= 2e for the same negative semidefinite tail.
    quartic_err = 3*tail_bound(hi, len(quartic), gap)+local_variation(quartic, lo, mid, hi)
    left, right = wedge(wave[i], wave[j], pairs), wedge(wave[k], wave[l], pairs)
    target = csum(rc.cmul((x, -y), csum((c*u, c*v) for c, (u, v) in zip(row, right)))
                  for (x, y), row in zip(left, canonical))
    amp, amp_hi = sqrt_bounds(squared_norm([target]))
    # Exact wave norm is sqrt(2). Each reference wave norm is < 1.42.
    # Both wedge norms are <= products of wave norms for the canonical
    # i<j inner product. Rephasings of individual spinors preserve |Gamma|.
    left_error = F(8, 5)*(werr[i]+werr[j])
    right_error = F(8, 5)*(werr[k]+werr[l])
    amp_err = 4*quartic_err+norm_inf(canonical)*(2*left_error+F(9, 4)*right_error)
    assert amp > amp_err, (n, float(amp), float(amp_err))
    lower = amp-amp_err
    upper = amp_hi+amp_err
    # Down/up-rounded decimal bounds (the underlying checks are rational).
    resolution = 10**20
    lo_int = (lower*resolution).__floor__()
    hi_int = (upper*resolution).__ceil__()
    archive = (Path(__file__).resolve().parents[1]/"data"/
               ("literal/literal_projection.json" if n == 3 else "four/n4_order4.json"))
    data = json.loads(archive.read_text())["cases"][0]
    w_archive = data["order4"]["quartic"]
    gram_error = max(abs(complex(w_archive["real"][a][b], w_archive["imag"][a][b])/data["alpha4"]
                         - float(quartic[1][a][b])) for a in range(len(pairs)) for b in range(len(pairs)))
    assert gram_error < 1e-13
    return dict(n=n, sorted_root_indices=[i,j,k,l], g_bracket=[str(lo), str(hi)],
                gamma_abs_lower=str(F(lo_int, resolution)), gamma_abs_upper=str(F(hi_int, resolution)),
                gamma_abs_central=float(amp), gamma_abs_error_upper=float(amp_err),
                lower_decimal=lo_int/resolution, upper_decimal=hi_int/resolution,
                full_quartic_operator_truncation_and_variation_upper=float(quartic_err),
                one_body_g_variation_and_tail_upper=float(variation),
                minimum_root_box_endpoint_gap=float(min_endpoint), mode_bounds=spinor,
                raw_K4_check_with_archived_literal_fock=gram_error,
                units="t0=lambda^2*v0^4*g^2, bare normal-ordered two-body matrix element per cell",
                scope="Numerical values accompany an exact rational nonvanishing proof over the "
                      "entire bracket. It concerns the bare order-lambda² quartic in the vacuum "
                      "normal ordering, projected onto the specified one-body states. It does not "
                      "establish an instability, interacting Fermi momenta, or a microscopic CFT.")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    collisions = json.loads(Path(__file__).with_name("quartet_collisions.json").read_text())
    results = [verify(record) for record in collisions]
    args.output.write_text(json.dumps(results, indent=2)+"\n")
    for c in results:
        print(c["n"], c["lower_decimal"], c["upper_decimal"], c["gamma_abs_central"],
              "K4 literal error", c["raw_K4_check_with_archived_literal_fock"], flush=True)


if __name__ == "__main__":
    main()
