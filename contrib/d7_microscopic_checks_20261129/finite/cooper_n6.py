"""Validated leading Cooper-transfer matrix of the reciprocal n=6 pilot.

Exact integer/interval calculations bound the rounded carrier inverse, literal
0/1/2-payload Fock reconstruction, and five normalized orthonormal-code Bloch
spinors. Reuse the published two-chart intervals for the ten simple roots.
Each row and column is ordered (+k,-k), in increasing positive k.
"""
from argparse import ArgumentParser
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations
from math import lcm
from pathlib import Path
from time import perf_counter
import hashlib
import json

import rational_conversion as rc
import quartet_collision as qc
import quartet_vertex as qv


class RoundedCarrier(rc.Carrier):
    """Signed payload walks with a validated scalar Green approximation."""

    def __init__(self, n, mass, bits=120):
        self.n, self.s, self.size = n, n+1, (n+1)**2
        self.den, self.gauges = 1 << bits, {}
        size = self.size
        near = [[k for k in range(size) if abs(i//self.s-k//self.s)+abs(i%self.s-k%self.s) == 1]
                for i in range(size)]
        # Decimal arithmetic proposes the integer numerators. The independent
        # rational inverse residual below establishes the error from scratch.
        with localcontext() as ctx:
            ctx.prec = 68
            diagonal = Decimal(2*mass.numerator)/mass.denominator
            table = [[diagonal if i == j else Decimal(-int(j in near[i])) for j in range(size)]
                     + [Decimal(int(j == i)) for j in range(size)] for i in range(size)]
            for i in range(size):
                pivot = table[i][i]
                table[i] = [x/pivot for x in table[i]]
                for j in range(size):
                    if i != j and table[j][i]:
                        factor = table[j][i]
                        table[j] = [x-factor*y for x, y in zip(table[j], table[i])]
            self.kernel = [[round((table[i][size+j]+table[j][size+i])*self.den/2)
                            for j in range(size)] for i in range(size)]
        a, d = mass.numerator, mass.denominator
        errors = [[2*a*self.kernel[i][j]-d*(sum(self.kernel[k][j] for k in near[i])
                         + self.den*int(i == j)) for j in range(size)] for i in range(size)]
        self.residual = F(max(qv.norm_inf(errors), qv.norm_inf(zip(*errors))), self.den*d)
        # cos(pi/8)=sqrt(2+sqrt(2))/2 < 37/40 by squaring twice.
        cos_upper = F(37, 40)
        assert 4*cos_upper**2-2 > 0 and (4*cos_upper**2-2)**2 > 2
        self.gap = 2*mass-4*cos_upper
        assert self.gap > F(1, 3)
        self.inverse_error = self.residual/self.gap


def physical_onsite(actual, sqrt2):
    n = actual["n"]
    mu, eta = F(actual["mu"]), F(actual["eta"])
    kl, kr = map(F, actual["kappaL"]), map(F, actual["kappaR"])
    kl, il = kl
    kr, ir = kr
    assert il == ir == 0 and n == 6
    half = [(2-sqrt2)/16, F(1, 8), (2+sqrt2)/16]
    weights = half+[F(1, 4)]+half[::-1]
    m = [[F(0)]*n for _ in range(n)]
    for i in range(n):
        m[i][i] = mu+eta*sum(weights[i+1:])
    for i in range(n-1):
        m[i][i+1] = m[i+1][i] = kl*sum(weights[i+2:])+kr*sum(weights[:i+1])
    return m


def integer_inertia(mat, unit, value):
    n = len(mat)
    a, b = value.numerator, value.denominator
    shifted = [[(b*x-(a*unit if i == j else 0), b*y) for j, (x, y) in enumerate(row)]
               for i, row in enumerate(mat)]
    signs = []
    for k in range(n+1):
        val = qc.determinant([row[:k] for row in shifted[:k]])[0] if k else 1
        assert val
        signs.append(val > 0)
    return sum(x != y for x, y in zip(signs, signs[1:]))


def positive_wave(record, m, t, h_error):
    lo, hi = map(F, record["bracket"])
    assert 0 < lo < hi
    if record["chart"] == "cot":
        lo, hi = 1/hi, 1/lo
    else:
        assert record["chart"] == "tan"
    phase = rc.unit((lo+hi)/2)
    phase_radius = (hi-lo)/(1+lo**2)
    n = len(m)
    h = [[(m[i][j]+phase[0]*(t[i][j]+t[j][i]), phase[1]*(t[i][j]-t[j][i]))
          for j in range(n)] for i in range(n)]
    unit = lcm(*(v.denominator for row in h for item in row for v in item))
    mat = [[(int(x*unit), int(y*unit)) for x, y in row] for row in h]
    tnorm = max(qv.norm_inf(t), qv.norm_inf(zip(*t)))
    variation = h_error+2*tnorm*phase_radius
    for power in range(1, 13):
        sigma = F(1, 10**power)
        if integer_inertia(mat, unit, sigma)-integer_inertia(mat, unit, -sigma) == 1:
            break
    else:
        raise ValueError("Could not isolate the crossing eigenvalue.")
    assert sigma > variation
    v, residual, norm_lo, norm_hi = qv.reference_spinor(mat, unit)
    assert norm_hi < F(1001, 1000)
    sin_angle = (residual+variation)/(sigma-variation)
    u_error = F(3, 2)*sin_angle+max(abs(norm_lo-1), abs(norm_hi-1))
    wave = v+[rc.cmul(phase, x) for x in v]
    wave_error = F(3, 2)*u_error+phase_radius*norm_hi
    # Each approximate wave has norm below 1.42, and each true one has
    # norm sqrt(2). The wedge of (+k,-k) is the product with time reversal.
    pair_error = 3*wave_error
    ans = []
    for i, j in combinations(range(2*n), 2):
        z = rc.cmul(wave[i], (wave[j][0], -wave[j][1]))
        ans.append(2*z[1])  # (J wedge conj J)_{ij} = +2i Im[J_i conj J_j]
    return ans, pair_error, dict(k_positive=record["k"],
        v_positive=record["physical_slope_decimal"], true_other_band_gap_lower=float(sigma-variation),
        normalized_reference_residual=float(residual), pair_vector_error_upper=float(pair_error),
        q_tan_root_bracket=[str(lo), str(hi)])


def run(input_path, certificate_path):
    started = perf_counter()
    inp = json.loads(input_path.read_text())
    cert = json.loads(certificate_path.read_text())
    assert inp == cert["controls"] and inp["n"] == 6
    assert cert["physical_states"] == 7 and cert["reciprocal"] and cert["simple_real_momenta"] == 10
    n = inp["n"]
    carrier = RoundedCarrier(n, F(inp["mass"]))
    coeff = carrier.coefficients(2)
    pairs, quartic = qv.quartic_matrices(carrier, coeff, order=2)
    w = quartic[1]
    assert len(pairs) == 66 and len(w) == 66
    # K4 contains five copies of R, four copies of C, and S^*...S.
    # ||C|| <= 2 and ||S||^2 = 2. The signed walk gauge preserves each norm.
    rnorm = 1/carrier.gap+carrier.inverse_error
    k4err = 160*rnorm**4*carrier.inverse_error
    # E2 - E_vac I <= 2e in norm; dGamma_2(E1 - E_vac I) <= 4e.
    werr = 6*k4err
    sqrt_lo, sqrt_hi = map(F, cert["sqrt2_bracket"])
    assert sqrt_lo**2 < 2 < sqrt_hi**2 and sqrt_lo > 0
    m = physical_onsite(inp, (sqrt_lo+sqrt_hi)/2)
    t = [[F(x) for x in row] for row in cert["T_dyadic_centre"]]
    delta_symbol = F(cert["total_centre_error_spectral_upper"])
    # Cross-check the independently contracted signed K2 hopping. The
    # triple-resolvent term has bound 2*2^2*3*rnorm^2*err_R. Off-diagonal
    # hopping is insensitive to the vacuum scalar.
    discrepancy = max(sum(abs(coeff[0][i][n+j]-t[i][j]) for j in range(n)) for i in range(n))
    k2err = 24*rnorm**2*carrier.inverse_error
    assert discrepancy <= n*(k2err+F(cert["T_centre_error_spectral_upper"]))
    roots = sorted((r for r in cert["roots"] if r["k"] > 0), key=lambda r:r["k"])
    assert len(roots) == 5
    waves = [positive_wave(r, m, t, delta_symbol) for r in roots]
    norm_w = qv.norm_inf(w)
    scale = 10**22
    matrix, lower, upper = [], [], []
    for vi, ei, _ in waves:
        center_row, low_row, high_row = [], [], []
        for vj, ej, _ in waves:
            val = sum(x*sum(v*c for v, c in zip(vj, row)) for x, row in zip(vi, w))
            # Both true pair vectors have norm <=2; the reference one has
            # norm <=(sqrt(2)*1.001)^2 <9/4. Time-reversed phase locking
            # removes independent signs/phases of the one-body eigenvectors.
            err = 4*werr+norm_w*(2*ei+F(9, 4)*ej)
            low = F(((val-err)*scale).__floor__(), scale)
            high = F(((val+err)*scale).__ceil__(), scale)
            center_row.append(float(val))
            low_row.append(str(low))
            high_row.append(str(high))
        matrix.append(center_row)
        lower.append(low_row)
        upper.append(high_row)
    off = [(i, j) for i, j in combinations(range(5), 2) if F(lower[i][j])*F(upper[i][j]) > 0]
    assert off
    return dict(n=n, physical_d=7, mass=inp["mass"], physical_inputs=inp, source_sha256={
        x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in (input_path, certificate_path)},
        scope="Order lambda² g⁴ v0⁴ local microscopically generated vacuum-normal-ordered "
              "quartic projected at the leading one-body Fermi states. No interacting RG-flow conclusion.",
        units="All matrix entries multiply g²*t0, t0=lambda² g² v0⁴; positively oriented waves per cell",
        gauge="Channels in increasing positive k. Pair operator c†(+k)c†(-k). "
              "u(-k)=conj u(+k), ||u||=1. J=(u,e^ik u). J wedge conj J=2i Im(J_a conj J_b), a<b.",
        charge_sectors=[0,2,4], payload_numbers=[0,1,2], pairs=[list(x) for x in pairs],
        grid_dimension=carrier.size, inverse_dyadic_bits=120,
        rational_inverse_residual_upper=float(carrier.residual), inverse_error_upper=float(carrier.inverse_error),
        independent_hopping_row_sum_difference=float(discrepancy), W4_operator_error_upper=float(werr),
        W4_operator_norm_upper=float(norm_w+werr), channels=[row[2] for row in waves],
        matrix=matrix, signed_intervals_lower=lower, signed_intervals_upper=upper,
        certified_nonzero_offdiagonal_pairs=[list(v) for v in off],
        runtime_seconds=perf_counter()-started)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--certificate", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.input, args.certificate)
    print("certified transfers", result["certified_nonzero_offdiagonal_pairs"],
          "elapsed", result["runtime_seconds"], flush=True)
    for row in result["matrix"]:
        print(" ".join(f"{x:+.9e}" for x in row), flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
