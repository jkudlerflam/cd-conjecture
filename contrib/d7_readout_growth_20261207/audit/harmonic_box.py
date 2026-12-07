"""Exclude all twelve unit roots near an old six-bit point with free WR1
and both imaginary swaps. Requires python-flint 0.9.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import arb, arb_mat, ctx, fmpq

from physical_wr1 import clock, profiles

HERE = Path(__file__).resolve().parent
CONTRIB = HERE.parents[1]
PRIOR = CONTRIB / "d7_seven_bit_retuning_20261203" / "certificate"
SIX = CONTRIB / "d7_larger_n_20261129" / "audit"
sys.path.insert(0, str(PRIOR))
from certify import hopping


def scalar(x):
    q = Fraction(x)
    return arb(fmpq(q.numerator, q.denominator))


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def symmetric_radius(r):
    return (-r).union(r)


def shifted_polynomial(coefficients, variables):
    return sum(c*v for c, v in zip(coefficients, variables))


def square(x):
    result = x*x
    return result.intersection(arb(0).union(abs(result).upper())) if x.contains(0) else result


def clock_generators(n):
    nums, den, (lo, hi) = clock(n, ctx.prec)
    theta = scalar(lo).union(scalar(hi))
    def weight(num):
        ans = arb(0)
        for b in reversed(num):
            ans = ans*theta + b
        return ans / den
    matrices = []
    # Real physical fields are (mu,eta,Re kL,Re kR). Imaginary generators
    # have their factor i removed. Their real matrices are antisymmetric.
    for name in ("N", "NL", "LL", "RR", "WR1", "iLL", "iRR"):
        mat = arb_mat(n, n)
        vals = list(map(weight, profiles(nums)[name.removeprefix("i")]))
        if name in ("N", "NL", "WR1"):
            for i, val in enumerate(vals):
                mat[i, i] = val
        else:
            for i, val in enumerate(vals):
                mat[i, i+1] = val
                mat[i+1, i] = -val if name.startswith("i") else val
        matrices.append(mat)
    return matrices


def trace_product(a, b):
    return (a*b).trace()


def trace_square(mats, params):
    # Preserve repeated parameters in each diagonal term as an exact square.
    return (sum(trace_product(m, m) * square(v) for m, v in zip(mats, params)) +
            2 * sum(trace_product(mats[i], mats[j]) * params[i] * params[j]
                    for i in range(len(mats)) for j in range(i)))


def box_test(path, radius, bits=512):
    ctx.prec = bits
    data = json.loads(path.read_text())
    n = data["n"]
    assert n == 6
    mass = scalar(data["mass"])
    assert mass > (2+arb(2).sqrt()).sqrt()
    real_center = [scalar(x) for x in (data["mu"], data["eta"],
                                      data["kappaL"][0], data["kappaR"][0])]
    transfer = hopping(n, mass)
    inv = transfer.inv()
    y = inv*transfer.transpose()
    generators = [inv*m for m in clock_generators(n)]
    originals, z, left, right = generators[:4], *generators[4:]
    z_trace, right_trace, left_trace = z.trace(), right.trace(), left.trace()
    assert abs(z_trace) > 0 and abs(right_trace) > 0

    # Enforce Re A1 = u and Im A1 = v by solving for zeta and Im kR.
    # R for Re X has components X0 + sum(dx_i * B_i) + u * Z.
    # I for Im X has components s*D + v*E, s=Im kL.
    Z = z / z_trace
    corrected = [m-m.trace()*Z for m in originals]
    base = arb_mat(n, n)
    for m, c in zip(corrected, real_center):
        base += c*m
    R_matrices = [base, *corrected, Z]
    D, E = left-(left_trace/right_trace)*right, right/right_trace
    physical_radius = scalar(radius)
    displacement = symmetric_radius(physical_radius)
    u = v = symmetric_radius(arb(12))
    params = [arb(1), *([displacement]*4), u]
    zeta = (u-sum((c+displacement)*m.trace() for c, m in zip(real_center, originals)))/z_trace
    denominator = shifted_polynomial([trace_product(m, D) for m in R_matrices], params)
    coupling = u-shifted_polynomial([trace_product(m, E) for m in R_matrices], params)
    # Im A2 = v*(u-tr(RE)) - s*tr(RD).
    assert abs(denominator) > 0, "Im A2 did not confine Im kL"
    free_phase = (coupling*v+symmetric_radius(arb(66)))/denominator
    other_phase = (v-left_trace*free_phase)/right_trace
    a2 = (y.trace() +
          (square(u) - trace_square(R_matrices, params) -
           square(v) + trace_square([D, E], [free_phase, v]))/2)
    assert abs(a2) > 66, "Second-harmonic contradiction not resolved on this box"
    return {"source": str(path.relative_to(CONTRIB)), "source_sha256": digest(path),
            "n": n, "mass": data["mass"], "real_center_mu_eta_kL_kR":
                [data["mu"], data["eta"], data["kappaL"][0], data["kappaR"][0]],
            "independent_real_halfwidth": radius,
            "free_controls": ["zeta", "Im kappaL", "Im kappaR"],
            "necessary_Re_A1_interval": "[-12,12]",
            "necessary_Im_A1_interval": "[-12,12]",
            "necessary_Im_A2_interval": "[-66,66]",
            "nonzero_WR1_trace": str(z_trace),
            "nonzero_right_phase_trace": str(right_trace),
            "necessary_zeta_ball": zeta.str(20),
            "Im_A2_elimination_denominator_ball": denominator.str(20),
            "necessary_Im_kL_ball": free_phase.str(20),
            "necessary_Im_kR_ball": other_phase.str(20),
            "Re_A2_on_necessary_domain": a2.str(20),
            "abs_Re_A2_lower_bound": str(abs(a2).lower().floor().unique_fmpz()),
            "all_twelve_unit_roots_excluded": True}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path, nargs="+")
    p.add_argument("--radius", default="0")
    p.add_argument("--bits", default=512, type=int)
    p.add_argument("-o", "--output", type=Path)
    args = p.parse_args()
    result = {"scope": "Six-bit WR1 leading symbol; exact fixed mass, four real intervals, three unrestricted controls.",
              "precision_bits": args.bits, "sources_sha256":
                  {str(f.relative_to(CONTRIB)): digest(f)
                   for f in (Path(__file__).resolve(), HERE/"physical_wr1.py", PRIOR/"certify.py")},
              "boxes": [box_test(path.resolve(), args.radius, args.bits) for path in args.input]}
    out = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(out)
    else:
        print(out, end="")


if __name__ == "__main__":
    main()
