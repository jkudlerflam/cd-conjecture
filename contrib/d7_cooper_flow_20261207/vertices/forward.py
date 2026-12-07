"""Certified antisymmetric forward and paired vertices of the real six-bit seed.

The rational centres need no square roots. A single-particle reference has
integer complex components divided by sqrt(N). A forward expectation (and a
transfer between conjugate pairs) has the rational denominator N_i*N_j.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import isqrt, lcm
from pathlib import Path
import sys

CONTRIB = Path(__file__).resolve().parents[2]
PRIOR = CONTRIB / "d7_microscopic_checks_20261129"
FINITE = PRIOR / "finite"
SEED = CONTRIB / "d7_larger_n_20261129/audit/input_n6_pilot.json"
CERTIFICATE = SEED.with_name("certificate_n6_pilot.json")
LITERAL = PRIOR / "data/cooper/n6_reciprocal.json"
OLD_BOUNDS = PRIOR / "data/cooper_bounds/cooper_n6_interval.json"
sys.path.insert(0, str(FINITE))
import cooper_n6 as previous
import quartet_collision as collision
import quartet_vertex as qv
import rational_conversion as rc


def conj(z):
    return z[0], -z[1]


def sub(z, w):
    return z[0]-w[0], z[1]-w[1]


def norm2(vec):
    return sum(x*x + y*y for x, y in vec)


def sqrt_bracket(z, places=42):
    scale = 10**places
    floor = isqrt(z.numerator * scale**2 // z.denominator)
    return Q(floor, scale), Q(floor+1, scale)


def display(q, places):
    scale = 10**places
    x = int(q*scale)
    assert Q(x, scale) == q
    main, tail = divmod(abs(x), scale)
    return f"{'-' if x < 0 else ''}{main}.{tail:0{places}d}"


def decimal_interval(box, places=29):
    scale = 10**places
    lo, hi = box
    return [display(Q((lo*scale).__floor__(), scale), places),
            display(Q((hi*scale).__ceil__(), scale), places)]


def pi_bracket():
    # Machin's identity and the first omitted term of alternating arctan.
    def atan_inverse(b, terms):
        center = sum(Q((-1)**i, (2*i+1)*b**(2*i+1)) for i in range(terms))
        rest = Q((-1)**terms, (2*terms+1)*b**(2*terms+1))
        return sorted((center, center+rest))

    a, b = atan_inverse(5, 32), atan_inverse(239, 10)
    return (16*a[0]-4*b[1], 16*a[1]-4*b[0])


def quotient_interval(numerator, positive_denominator):
    assert positive_denominator[0] > 0
    vals = [x/y for x in numerator for y in positive_denominator]
    return min(vals), max(vals)


@dataclass
class Wave:
    values: list
    unit2: int
    error: Q
    phase: tuple
    phase_err: Q

    def time_reverse(self):
        return Wave([conj(x) for x in self.values], self.unit2, self.error,
                    conj(self.phase), self.phase_err)


def reference_mode(root, m, t, symbol_err):
    lo, hi = map(Q, root["bracket"])
    assert 0 < lo < hi
    q = (lo + hi)/2
    phase = rc.unit(q)
    if root["chart"] == "cot":
        phase = -phase[0], phase[1]
    else:
        assert root["chart"] == "tan"
    # |dz/dq| <= 2 in either chart. The true root is at most (hi-lo)/2 away.
    phase_err = hi-lo
    n = len(m)
    h = [[(m[a][b]+phase[0]*(t[a][b]+t[b][a]), phase[1]*(t[a][b]-t[b][a]))
          for b in range(n)] for a in range(n)]
    den = lcm(*(x.denominator for row in h for z in row for x in z))
    mat = [[(int(x*den), int(y*den)) for x, y in row] for row in h]
    # Use a longest-diagonal adjugate column, rounded relative to its largest
    # entry. Certify it a posteriori; it need not have an exact zero residual.
    diag = [collision.determinant([row[:j]+row[j+1:] for i, row in enumerate(mat) if i!=j])[0]
            for j in range(n)]
    j = max(range(n), key=lambda a:abs(diag[a]))
    raw = []
    for i in range(n):
        minor = [row[:i]+row[i+1:] for r, row in enumerate(mat) if r != j]
        raw.append(tuple((-1)**(i+j)*v for v in collision.determinant(minor)))
    scale = max(abs(x) for z in raw for x in z)
    spin = [tuple(round(Q(x*(1<<128), scale)) for x in z) for z in raw]
    length2 = norm2(spin)
    image = [qv.csum(rc.cmul(x, y) for x, y in zip(row, spin)) for row in mat]
    residual = sqrt_bracket(Q(norm2(image), den**2*length2))[1]
    sigma = Q(1, 100)
    assert previous.integer_inertia(mat, den, sigma)-previous.integer_inertia(mat, den, -sigma) == 1
    tnorm = max(qv.norm_inf(t), qv.norm_inf(zip(*t)))
    variation = symbol_err+2*tnorm*phase_err
    assert variation < sigma
    # Other physical eigenvalues at the actual root lie outside the interval
    # ±(sigma-variation). For aligned unit vectors distance <= sqrt(2) sinθ.
    angle = (residual+variation)/(sigma-variation)
    wave_err = Q(3, 2)**2*angle+phase_err
    zd = lcm(*(x.denominator for x in phase))
    zi = tuple(int(x*zd) for x in phase)
    wave = [(zd*a, zd*b) for a, b in spin]+[rc.cmul(zi, z) for z in spin]
    unit2 = zd**2*length2
    assert norm2(wave) == 2*unit2
    v_lo, v_hi = map(Q, root["physical_slope_interval"])
    assert v_lo*v_hi > 0
    sign = 1 if v_lo > 0 else -1
    speed = tuple(sorted((abs(v_lo), abs(v_hi))))
    info = dict(k_positive=root["k"], positive_k_slope_sign=sign,
                v_over_t0=decimal_interval(speed, 33),
                reference_spinor_residual_upper=decimal_interval((0*residual, residual), 42)[1],
                two_cell_wave_error_upper=decimal_interval((0*wave_err, wave_err), 33)[1])
    positive = Wave(wave, unit2, wave_err, phase, phase_err)
    return (positive if sign>0 else positive.time_reverse()), speed, info


def pair_product_margin(waves):
    # Ten ordered branch labels with the first five R and the last five L.
    products = []
    for a, b in combinations_with_replacement(range(len(waves)), 2):
        p = rc.cmul(waves[a].phase, waves[b].phase)
        err = waves[a].phase_err+waves[b].phase_err
        products.append(((a,b), p, err))
    best = best_distinct = None
    zero_pairs = [(i, i+5) for i in range(5)]
    num_resonant = num_other = num_other_distinct = 0
    for (lab1, p1, e1), (lab2, p2, e2) in combinations(products, 2):
        if lab1 in zero_pairs and lab2 in zero_pairs:
            assert p1==p2==(1, 0)
            num_resonant += 1
            continue
        minimum = sqrt_bracket(sum(x*x for x in sub(p1, p2)))[0]-e1-e2
        assert minimum > 0
        num_other += 1
        if best is None or minimum < best[0]:
            best = minimum, lab1, lab2
        if lab1[0]!=lab1[1] and lab2[0]!=lab2[1]:
            num_other_distinct += 1
            if best_distinct is None or minimum < best_distinct[0]:
                best_distinct = minimum, lab1, lab2
    assert num_resonant == 10 and len(products)==55
    assert num_other==1475 and num_other_distinct==980
    return dict(distinct_unordered_pairs_with_repetition=len(products),
                unordered_pairs_distinct_branches=45,
                nonresonant_comparisons_with_repetition=num_other,
                nonresonant_comparisons_distinct_branches=num_other_distinct,
                resonant_pair_of_pairs=num_resonant, pair_product_chord_strict_lower=
                decimal_interval((best[0],best[0]), 21)[0],
                limiting_labels_zero_based_order_R_then_L=best[1:],
                distinct_branch_chord_strict_lower=decimal_interval((best_distinct[0],best_distinct[0]),21)[0],
                distinct_branch_limiting_labels=best_distinct[1:])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def kernel_image(w, a):
    return [[dot(row, components) for row in w] for components in zip(*a)]


def quadratic(a, wa):
    return sum(dot(row, image) for row, image in zip(zip(*a), wa))


def forward(w, wden, a, b, wnorm, werr, pairs):
    # Exposing both orderings of a wedge distinguishes exchange from a second
    # independent density coupling. These separate terms use the chosen i<j basis.
    direct_order = [rc.cmul(a.values[i], b.values[j]) for i, j in pairs]
    exchanged_order = [rc.cmul(a.values[j], b.values[i]) for i, j in pairs]
    d = kernel_image(w, direct_order)
    x = kernel_image(w, exchanged_order)
    den = wden*a.unit2*b.unit2
    direct = Q(quadratic(direct_order, d)+quadratic(exchanged_order, x), den)
    exchange = Q(2*quadratic(direct_order, x), den)
    value = direct-exchange
    error_pair = Q(3,2)*(a.error+b.error)
    # Both reference and true waves have norm sqrt(2); every wedge has norm <=2.
    error = 4*werr+4*wnorm*error_pair
    return value, (value-error,value+error), direct, exchange


def cooper(w, wden, modes, wnorm, werr, pairs):
    weights = []
    for wave in modes:
        # R ∧ L=R ∧ conjugate(R)=2i Im[R_i conjugate(R_j)].
        weights.append([2*rc.cmul(wave.values[a],conj(wave.values[b]))[1] for a,b in pairs])
    images = [[dot(row, v) for row in w] for v in weights]
    values, boxes = [], []
    for i, wi in enumerate(modes):
        vals, bounds = [], []
        for j, wj in enumerate(modes):
            x = Q(dot(weights[i], images[j]), wden*wi.unit2*wj.unit2)
            err = 4*werr+6*wnorm*(wi.error+wj.error)
            vals.append(x)
            bounds.append((x-err, x+err))
        values.append(vals)
        boxes.append(bounds)
    return values, boxes


def compute():
    data, cert = [json.loads(p.read_text()) for p in (SEED, CERTIFICATE)]
    assert cert["controls"] == data and cert["physical_states"]==7 and data["n"]==6
    assert cert["reciprocal"] and cert["simple_real_momenta"]==10
    carrier = previous.RoundedCarrier(6, Q(data["mass"]), bits=120)
    coeff = carrier.coefficients(2)
    pairs, quartic = qv.quartic_matrices(carrier, coeff, 2)
    w = quartic[1]
    assert len(pairs)==66 and all(w[i][j]==w[j][i] for i, j in combinations(range(66),2))
    rnorm = 1/carrier.gap+carrier.inverse_error
    # In the previous port reconstruction ||S||²=2 and ||C||<=2; the
    # difference of five Green operators telescopes, then vacuum/one-body
    # subtraction costs a factor six in the two-particle block.
    werr = 6*160*rnorm**4*carrier.inverse_error
    wnorm = qv.norm_inf(w)
    wden = lcm(*(x.denominator for row in w for x in row))
    wi = [[int(x*wden) for x in row] for row in w]
    sqrt_lo, sqrt_hi = map(Q,cert["sqrt2_bracket"])
    assert sqrt_lo**2 < 2 < sqrt_hi**2 and sqrt_lo > 0
    m = previous.physical_onsite(data, (sqrt_lo+sqrt_hi)/2)
    t = [[Q(x) for x in row] for row in cert["T_dyadic_centre"]]
    discrepancy = max(sum(abs(coeff[0][i][6+j]-t[i][j]) for j in range(6)) for i in range(6))
    assert discrepancy <= 6*(24*rnorm**2*carrier.inverse_error+Q(cert["T_centre_error_spectral_upper"]))
    err = Q(cert["total_centre_error_spectral_upper"])
    roots = sorted((r for r in cert["roots"] if r["k"]>0), key=lambda r:r["k"])
    right, speeds, info = zip(*(reference_mode(r, m, t, err) for r in roots))
    left = [x.time_reverse() for x in right]
    kinematics = pair_product_margin(list(right)+left)
    c, c_box = cooper(wi, wden, right, wnorm, werr, pairs)
    z = Q(0)
    forward_data = {}
    for name, partner in (("F_RL", left),("F_RR",right)):
        vals, bounds, direct, exchange = [], [], [], []
        for i in range(5):
            row = [forward(wi, wden, right[i], b, wnorm, werr, pairs) for b in partner]
            if name=="F_RR":  # Each wedge of identical spinors is exactly zero.
                assert row[i][0] == 0
                row[i] = z, (z,z), row[i][2], row[i][3]
            vrow, brow, drow, xrow = zip(*row)
            vals.append(vrow)
            bounds.append(brow)
            direct.append(drow)
            exchange.append(xrow)
        assert all(vals[i][j]==vals[j][i] for i,j in combinations(range(5),2))
        forward_data[name] = (vals, bounds, direct, exchange)
    f, fbox, _, _ = forward_data["F_RL"]
    assert all(f[i][i]==c[i][i] for i in range(5))
    old = json.loads(OLD_BOUNDS.read_text())
    for i in range(5):
        for j in range(5):
            lo, hi = Q(old["signed_intervals_lower"][i][j]), Q(old["signed_intervals_upper"][i][j])
            signs = info[i]["positive_k_slope_sign"]*info[j]["positive_k_slope_sign"]
            endpoints = sorted(signs*x for x in c_box[i][j])
            assert lo <= endpoints[0] <= endpoints[1] <= hi
    literal, = json.loads(LITERAL.read_text())["cases"]
    assert literal["inputs"]["charges"]==[0,1,2] and literal["code_states"]==79
    assert all(a==0 for row in literal["order4"]["quartic"]["imag"] for a in row)
    archival = literal["order4"]["quartic"]["real"]
    factor = Q(literal["alpha4"])
    discrepancy = max(sum(abs(Q(a)/factor-b) for a,b in zip(row_l,row_w))
                      for row_l,row_w in zip(archival,w))
    assert discrepancy < Q(1, 10**12)
    pi_lo, pi_hi = pi_bracket()
    normalized = []
    for i, si in enumerate(speeds):
        row = []
        for j, sj in enumerate(speeds):
            den = (pi_lo*(si[0]+sj[0]), pi_hi*(si[1]+sj[1]))
            row.append(quotient_interval(fbox[i][j], den))
        normalized.append(row)
    db = []
    for i in range(5):
        row = []
        for j in range(5):
            fii, fjj, fij = normalized[i][i], normalized[j][j], normalized[i][j]
            row.append((fii[0]+fjj[0]-2*fij[1], fii[1]+fjj[1]-2*fij[0]) if i!=j else (z,z))
        db.append(row)
    sources = [Path(__file__), SEED, CERTIFICATE, OLD_BOUNDS, LITERAL]+[
        Path(mod.__file__) for mod in (previous, collision, qv, rc)]
    files = {str(p.relative_to(CONTRIB.parent)):sha256(p.read_bytes()).hexdigest() for p in sources}
    floats = lambda a:[[float(x) for x in row] for row in a]
    boxes = lambda a,k:[[decimal_interval(b,k) for b in row] for row in a]
    result = dict(physical_d=7, n=6, controls=data, units="W per g^2*t0 per cell; v per t0 in cell momentum",
                  channel_basis="sorted positive k, R at signed momentum, C in R dagger L dagger order",
                  right_sign=[r["positive_k_slope_sign"] for r in info],
                  v=[float(sum(box)/2) for box in speeds], channels=info, kinematics=kinematics,
                  C_RL=floats(c), delta_coefficient=floats([[sum(b)/2 for b in row] for row in db]),
                  enclosures_decimal={"C_RL":boxes(c_box,29),"delta_coefficient":boxes(db,9)},
                  ordered_orbital_forward_terms={},
                  checks=dict(grid_inverse_norm_error_upper=decimal_interval((z,carrier.inverse_error),41)[1],
                              W_approx_error_upper=decimal_interval((z,werr),36)[1],
                              W_approx_max_row_sum_upper=decimal_interval((z,wnorm),18)[1],
                              literal_W_difference_max_row_sum=float(discrepancy),
                              pi_width_upper=decimal_interval((z,pi_hi-pi_lo),51)[1]),
                  sources_sha256=files)
    for name,(vals,bounds,direct,exchange) in forward_data.items():
        result[name] = floats(vals)
        result["enclosures_decimal"][name] = boxes(bounds,29)
        result["ordered_orbital_forward_terms"][name] = dict(direct=floats(direct), exchange=floats(exchange))
    return result


if __name__ == "__main__":
    arg = ArgumentParser(description=__doc__)
    arg.add_argument("--output", type=Path, required=True)
    out = arg.parse_args().output
    result = compute()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False)+"\n")
    print("vertices certified, Δ(1,5) coefficient", result["enclosures_decimal"]["delta_coefficient"][0][4])
    print("non-Cooper pair chord lower", result["kinematics"]["pair_product_chord_strict_lower"])
