"""Certify the fifth-root sensitivity to the WR1 readout at three real anchors.

Only 4 by 4 systems and 5 by 5 determinants enter. Fractions at rational
centres, elementary input enclosures, and a contraction bound validate
both the fixed-node root and its derivative there. Optional numerical
singular values in physical node normalization require NumPy.
"""

from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import json
import sys


TEAM_A = Path(__file__).resolve().parents[3] / "d7_larger_n_20261129"
sys.path.insert(0, str(TEAM_A / "audit"))
from algebraic_n5 import cubic_clock
from physical import carrier_hopping, clock_controls, gaussian_det, inverse, matvec


N = 5
BITS = 208
UNIT = F(1, 10**45)
RADIUS = F(1, 10**29)


def norm_inf(matrix):
    return max(sum(map(abs, row)) for row in matrix)


def scalar_product(left, right):
    return sum(x*y for x, y in zip(left, right))


def decimal_interval(centre, error, places):
    scale = 10**places
    left = int((centre-error)*scale//1)
    right = -int(-(centre+error)*scale//1)
    def number(integer):
        whole, digits = divmod(abs(integer), scale)
        sign = "-" if integer < 0 else ""
        return f"{sign}{whole}.{digits:0{places}d}"
    return [number(left), number(right)]


def sqrt_box(lo, hi):
    scale = 1 << BITS
    def lower(x):
        return F(isqrt((x.numerator*scale**2)//x.denominator), scale)
    return lower(lo), lower(hi)+F(1, scale)


def nodes():
    r, s = sqrt_box(F(2), F(2))
    large = tuple(v/2 for v in sqrt_box(2+r, 2+s))
    small = tuple(v/2 for v in sqrt_box(2-s, 2-r))
    a, b = sum(large)/2, sum(small)/2
    radius = max(large[1]-large[0], small[1]-small[0])/2
    return [(a, b), (b, a), (-b, a), (-a, b)], radius


def physical_basis(weights):
    p, left, right = clock_controls(weights)
    bases = []
    for diag, off in (([1]*5, [0]*4), (p, [0]*4), ([0]*5, left),
                      ([0]*5, right), (weights[:-1], [0]*4)):
        b = [[F(0)]*N for _ in range(N)]
        for i, v in enumerate(diag):
            b[i][i] = F(v)
        for i, v in enumerate(off):
            b[i][i+1] = b[i+1][i] = F(v)
        bases.append(b)
    return bases


def off_cofactor(matrix, i, j):
    minor = [row[:j]+row[j+1:] for t, row in enumerate(matrix) if i != t]
    return (-1)**(i+j)*gaussian_det(minor)[0]


def evaluation(q, t, bases, phases):
    onsite = [[sum(a*b[i][j] for a, b in zip(q, bases))
               for j in range(N)] for i in range(N)]
    determinants, gradients, entry_norm = [], [], F(0)
    for x, y in phases:
        h = [[(onsite[i][j]+x*(t[i][j]+t[j][i]), y*(t[i][j]-t[j][i]))
              for j in range(N)] for i in range(N)]
        entry_norm = max(entry_norm, max(abs(re)+abs(im) for row in h for re, im in row))
        d, imag = gaussian_det(h)
        assert imag == 0
        diag = [off_cofactor(h, i, i) for i in range(N)]
        off = [off_cofactor(h, i, i+1) for i in range(N-1)]
        determinants.append(d)
        gradients.append([sum(b[i][i]*diag[i] for i in range(N))
                          + 2*sum(b[i][i+1]*off[i] for i in range(N-1))
                          for b in bases])
    return determinants, gradients, entry_norm


def rational_point_roots(q, t, bases, cosines, error_b):
    """Prove the count at the displayed terminating decimals themselves."""
    onsite = [[sum(v*b[i][j] for v, b in zip(q, bases)) for j in range(N)] for i in range(N)]
    t_max = max(abs(v) for row in t for v in row)
    signs = []
    gaps = []
    for centre in sorted(cosines):
        xmid = F(round(1000*centre), 1000)
        lo, hi = xmid-F(2, 1000), xmid+F(2, 1000)
        endpoint_signs = []
        for x in (lo, hi):
            ylo, yhi = sqrt_box(abs(1-x*x), abs(1-x*x))
            y = (ylo+yhi)/2
            h = []
            for i in range(N):
                row = []
                for j in range(N):
                    re = onsite[i][j]+x*(t[i][j]+t[j][i])
                    v = y*(t[i][j]-t[j][i])
                    row.append((re, v) if abs(x) < 1 else (re+v, F(0)))
                h.append(row)
            det, im = gaussian_det(h)
            assert im == 0
            error = sum(map(abs, q))*error_b + t_max*(yhi-ylo)
            entry_bound = max(abs(re)+abs(imag) for row in h for re, imag in row) + error
            det_error = factorial(N)*N*entry_bound**(N-1)*error
            gaps.append(abs(det)-det_error)
            assert gaps[-1] > 0
            endpoint_signs.append(1 if det > 0 else -1)
        assert endpoint_signs[0]*endpoint_signs[1] == -1
        signs.append((lo, hi))
    assert all(a[1] < b[0] for a, b in zip(signs, signs[1:]))
    assert all(lo > -1 and hi < 1 or hi < -1 or 1 < lo for lo, hi in signs)
    return dict(cosine_brackets=[[str(a),str(b)] for a,b in signs],
                roots_on_physical_circle=2*sum(a > -1 and b < 1 for a,b in signs),
                smallest_endpoint_determinant_guard=float(min(gaps)))


def certify_anchor(seed, zeta, t, inverse_t, bases, phases, error_b, error_phase,
                   certify_rounded=False):
    q = [F(s) for s in seed] + [F(zeta)]
    # Re-round each Newton update to prevent denominator growth.
    for _ in range(6):
        f, g, _ = evaluation(q, t, bases, phases)
        correction = matvec(inverse([row[:4] for row in g]), f)
        q[:4] = [round((v-d)/UNIT)*UNIT for v, d in zip(q[:4], correction)]
    f, g, entry_norm = evaluation(q, t, bases, phases)
    inv_g = inverse([row[:4] for row in g])
    inv_norm = norm_inf(inv_g)
    # Both rational-centre and true matrix entries lie in the unit disc.
    # On the four-parameter box, centre/box differences in a complex entry
    # are bounded with |Re|+|Im|. Each true basis entry has magnitude ≤1.
    t_max = max(abs(v) for row in t for v in row)
    h_error_0 = sum(map(abs, q))*error_b + 4*t_max*error_phase
    h_error = h_error_0 + 4*RADIUS
    assert entry_norm + h_error < 1
    # Entrywise Leibniz estimates for det and one control derivative.
    common = factorial(N)*N
    f_error = common*h_error_0
    j_error = common*(error_b+(N-1)*h_error)
    lipschitz = 4*inv_norm*j_error
    step = max(map(abs, matvec(inv_g, f))) + inv_norm*f_error
    assert lipschitz < 1 and step < RADIUS*(1-lipschitz)
    tangent = [-v for v in matvec(inv_g, [row[4] for row in g])]
    tangent_error = (inv_norm*j_error+lipschitz*max(map(abs, tangent)))/(1-lipschitz)
    row = [-sum(inverse_t[i][j]*b[j][i] for i in range(N) for j in range(N))/2
           for b in bases]
    row_error = error_b*sum(abs(v) for line in inverse_t for v in line)/2
    x5 = scalar_product(row, q)
    x5_error = sum(map(abs, row[:4]))*RADIUS + row_error*(sum(map(abs, q))+4*RADIUS)
    dx = row[4]+scalar_product(row[:4], tangent)
    dx_error = sum(map(abs, row[:4]))*tangent_error + row_error*(1+sum(map(abs, tangent))+4*tangent_error)
    assert abs(dx) > dx_error
    outside = abs(x5) > 1+x5_error
    if not outside:
        assert abs(x5) < 1-x5_error
        assert all(abs(x5-x) > x5_error+error_phase for x, _ in phases)
    assert x5_error < F(1, 10**18) and dx_error < F(1, 1000)
    # In physical normalization, divide each determinant derivative by
    # the derivative for mu I. At a simple root this is Hellmann–Feynman.
    import numpy as np
    physical = np.array([[float(v/r[0]) for v in r] for r in g])
    extended = np.vstack((physical, np.asarray(row, float)/np.linalg.norm(np.asarray(row, float))))
    other_product = [float(r[0]) for r in g]
    det_t, _ = gaussian_det([[(v, F(0)) for v in r] for r in t])
    record = dict(
        reciprocal_controls_45dp=[str((int(v/UNIT))) for v in q[:4]],
        centre_decimal_denominator=10**45, certified_control_radius=str(RADIUS), fixed_zeta=str(zeta),
        contraction_upper=float(lipschitz), newton_displacement_upper=float(step),
        x5=float(x5), x5_certified_interval=decimal_interval(x5, x5_error, 15),
        certified_simple_reciprocal_roots=8 if outside else 10,
        derivative_controls_per_zeta=[float(x) for x in tangent],
        derivative_controls_certified_max_error=float(tangent_error),
        x5_derivative_along_four_nodes=float(dx), derivative_certified_interval=decimal_interval(dx, dx_error, 8),
        tangent_abs_zeta_for_unit_cosine_change=float(1/abs(dx)),
        unconstrained_x5_trace_row=[float(x) for x in row],
        fifth_zero_linear_predictor_zeta=float(-x5/dx),
        condition_4x4_physical_nodes=float(np.linalg.cond(physical[:, :4])),
        condition_5x5_physical_nodes_unit_trace_row=float(np.linalg.cond(extended)),
        simple_band_product_other_eigenvalues=other_product,
        spectral_energy_matching_one_fifth_harmonic=[abs(float(det_t)/v) for v in other_product],
    )
    if certify_rounded:
        explicit = rational_point_roots(q, t, bases, [x for x, _ in phases]+[x5], error_b)
        assert explicit["roots_on_physical_circle"] == record["certified_simple_reciprocal_roots"]
        record["finite_decimal_root_proof"] = explicit
    return record


def main():
    weights, _, weight_error = cubic_clock(BITS)
    bases = physical_basis(weights)
    t = carrier_hopping(N, F(2))
    inverse_t = inverse(t)
    phases, phase_error = nodes()
    anchors = json.loads((TEAM_A / "continuation" / "anchors5.json").read_text())
    args = t, inverse_t, bases, phases, 6*weight_error, phase_error
    records = [certify_anchor(seed, F(0), *args)
               for seed in anchors["by_mass"]["2"]]
    projective_path = Path(__file__).resolve().parents[1] / "projective" / "input_n5_first.json"
    candidate = json.loads(projective_path.read_text())
    seed = [candidate["mu"], candidate["eta"], candidate["kappaL"][0], candidate["kappaR"][0]]
    reciprocal = []
    for micro in (0, -1, 1, -3, 3):
        zeta = F(candidate["zeta"]) + F(micro, 10**6)
        result = certify_anchor(seed, zeta, *args, certify_rounded=True)
        result["readout_displacement"] = str(F(micro, 10**6))
        reciprocal.append(result)
    print(json.dumps(dict(
        scope="Local real four-node branches at mass 2, zeta=0, with WR1 readout",
        seeds_source="d7_larger_n_20261129/continuation/anchors5.json, mass-2 input order",
        control_order=["mu", "eta", "real_kappa_L", "real_kappa_R", "zeta"],
        momenta="(1,3,5,7) pi/8", trig_enclosure_bits=BITS,
        zero_readout_team_a_anchors=records,
        compensated_readout_checks_near_new_real_seed=reciprocal,
    ), indent=2))


if __name__ == "__main__":
    main()
