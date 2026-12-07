"""Isolate the remaining reciprocal Bloch moduli and the sixth harmonic on
a certified seven-bit, six-pair WR1 member."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

from certify_point import CONTRIB, HERE, PRIOR, matrices, upper_decimal
from harmonic_box import square
from certify import chart, determinant_polynomial, lower_decimal, real_roots
from harmonic_test import laurent


def residual(path):
    ctx.prec = 768
    data = json.loads(path.read_text())
    assert data["n"] == 7
    m,t = matrices(data)
    _, _, pen, zero, infinity = chart(m,t)
    p = determinant_polynomial(pen, zero, infinity)
    qs, _ = real_roots(p, 144)
    d = p.degree()
    assert len(qs) == d-2 == 12
    real_sum = arb(0)
    real_e2 = arb(0)
    for q in qs:
        real_e2 += q*real_sum
        real_sum += q
    other_sum = -p[d-1]/p[d] - real_sum
    product = p[d-2]/p[d] - real_e2 - real_sum*other_sum
    x = other_sum/2
    y2 = product-square(x)
    assert y2 > 0
    y = y2.sqrt()
    # Any chosen real-Cayley chart rotation has unit modulus.
    inside = ((square(1-y)+square(x))/(square(1+y)+square(x))).sqrt()
    assert inside > 0 and inside < 1
    # j=0 is F7, j=1 is F6; use weights for the zero Fourier coefficient.
    coeffs = [abs(laurent(p,j)) for j in range(8)]
    scale = coeffs[1]
    assert scale > 0
    remainder = (sum(w for j,w in enumerate(coeffs[:7]) if j != 1)+coeffs[-1]/2)/scale
    derivative = sum((7-j)*w for j,w in enumerate(coeffs[:7]) if j!=1)/(6*scale)
    files = [path, Path(__file__).resolve(), HERE/"certify_point.py", HERE/"harmonic_box.py",
             HERE/"physical_wr1.py", PRIOR/"certify.py", PRIOR/"harmonic_test.py"]
    return {"source_sha256": {str(f.relative_to(CONTRIB)): sha256(f.read_bytes()).hexdigest() for f in files},
            "n": 7, "total_Bloch_degree": d, "unit_roots": len(qs),
            "inner_Bloch_modulus_lower": lower_decimal(inside),
            "inner_Bloch_modulus_upper": upper_decimal(inside),
            "outer_Bloch_modulus_lower": lower_decimal(1/inside),
            "outer_Bloch_modulus_upper": upper_decimal(1/inside),
            "abs_F6": scale.str(22), "abs_F7_over_abs_F6_upper": upper_decimal(coeffs[0]/scale),
            "amplitude_remainder_over_2abs_F6_upper": upper_decimal(remainder),
            "derivative_remainder_over_12abs_F6_upper": upper_decimal(derivative)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    args = p.parse_args()
    print(json.dumps(residual(args.input.resolve()),indent=2))
