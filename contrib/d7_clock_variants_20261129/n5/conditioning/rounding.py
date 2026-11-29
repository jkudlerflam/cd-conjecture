"""Count reciprocal roots after simultaneous decimal rounding of five real controls."""

from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json

from fixed_nodes import BITS, N, carrier_hopping, cubic_clock, evaluation, inverse, matvec, physical_basis


def count_bernstein(centres, errors):
    intervals = [(c-e, c+e) for c, e in zip(centres, errors)]
    def visit(boxes):
        signs = [1 if lo > 0 else -1 if hi < 0 else 0 for lo, hi in boxes]
        assert all(signs)
        variations = sum(a != b for a, b in zip(signs, signs[1:]))
        if variations <= 1:
            return variations, 1
        layers = [boxes]
        while len(layers[-1]) > 1:
            row = layers[-1]
            layers.append([((a[0]+b[0])/2, (a[1]+b[1])/2) for a, b in zip(row, row[1:])])
        left, n_left = visit([row[0] for row in layers])
        right, n_right = visit([row[-1] for row in reversed(layers)])
        return left+right, n_left+n_right
    return visit(intervals)


def main():
    point = Path(__file__).resolve().parents[1] / "projective" / "input_n5_first.json"
    data = json.loads(point.read_text())
    q0 = list(map(F, [data["mu"], data["eta"], data["kappaL"][0], data["kappaR"][0], data["zeta"]]))
    t = carrier_hopping(N, F(2))
    w, _, e = cubic_clock(BITS)
    bases = physical_basis(w)
    xs = [F(-1), F(-3, 5), F(0), F(3, 5), F(4, 5), F(1)]
    ys = [F(0), F(4, 5), F(1), F(4, 5), F(3, 5), F(0)]
    phases = list(zip(xs, ys))
    us = [(x+1)/2 for x in xs]
    transform = inverse([[comb(N,j)*u**j*(1-u)**(N-j) for j in range(N+1)] for u in us])
    output = []
    for places in range(7, 18):
        unit = 10**places
        q = [F(round(v*unit),unit) for v in q0]
        dets, _, entry_bound = evaluation(q, t, bases, phases)
        dh = 6*e*sum(map(abs,q))
        det_error = factorial(N)*N*(entry_bound+dh)**(N-1)*dh
        bcentres = matvec(transform, dets)
        berrors = [sum(map(abs, row))*det_error for row in transform]
        num, leaves = count_bernstein(bcentres, berrors)
        output.append(dict(decimal_places=places, reciprocal_fermi_momenta=2*num, bernstein_leaves=leaves,
                           real_integer_numerators=[round(v*unit) for v in q], common_denominator=unit))
    print(json.dumps(dict(source="n5/projective/input_n5_first.json",
                          physical_real_order=["mu","eta","Re kappaL","Re kappaR","zeta"],
                          imaginary_swaps=0, mass=2, records=output),indent=2))


if __name__ == "__main__":
    main()
