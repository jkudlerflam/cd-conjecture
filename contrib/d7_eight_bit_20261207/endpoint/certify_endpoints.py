"""Exhaustive simultaneous-endpoint Pfaffian certificates for the original n=8 chain."""
import argparse
import json
from pathlib import Path
import sys

from flint import arb, arb_mat, arb_poly, ctx, fmpq

from pfaffian import pfaffian_forms

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'd7_seven_bit_retuning_20261203/certificate'))
import certify as physical


def residual_bound(transfer, left, right, u, v):
    """Enclose Q(y)=det(S+wT−Tᵀ/w)/(y²−1) at an exact simultaneous zero."""
    skew = arb_mat(8, 8)
    for i in range(7):
        skew[i, i+1] = u * left[i] + v * right[i]
        skew[i+1, i] = -skew[i, i+1]
    def determinant(w):
        return (skew + w * transfer - transfer.transpose() / w).det()
    # Seven distinct real y, evaluated away from y=±1. Algebra guarantees degree ≤6.
    ws = [arb(fmpq(p, q)) for p, q in ((-3,1),(-2,1),(-13,10),(6,5),(8,5),(2,1),(3,1))]
    ys = [(w + 1/w) / 2 for w in ws]
    vals = [determinant(w) / (y*y - 1) for w, y in zip(ws, ys)]
    q = arb_poly.interpolate(ys, vals, algorithm='newton')
    cross = arb(fmpq(5, 2))
    y = (cross + 1/cross) / 2
    assert determinant(cross).overlaps((y*y - 1) * q(y))
    dominance = abs(q[0]) / sum(abs(q[j]) for j in range(1, 7))
    assert dominance > 1, dominance
    return physical.lower_decimal(dominance)


def certify_mass(mass, root_bits):
    transfer = physical.hopping(8, physical.literal(mass))
    assert not transfer.det().contains(0)
    s = arb(5).sqrt()
    weights = [x/40 for x in (3-s,5-s,3+s,5+s,arb(8),5+s,3+s,5-s,3-s)]
    left = [sum(weights[i+2:]) for i in range(7)]
    right = [sum(weights[:i+1]) for i in range(7)]
    rows = [[transfer[i,j] for j in range(8)] for i in range(8)]
    p0,p1,p2,p3,p4 = map(arb_poly, pfaffian_forms(rows,left,right,scalar=arb))
    assert not p0[0].contains(0)  # Zero swaps are not a solution.
    sextic = p0*p3*p3 - p1*p2*p3 + p1*p1*p4
    assert sextic.degree() == 6 and not sextic[6].contains(0)  # No direction u=0.
    roots, cover = physical.real_roots(sextic, root_bits)
    assert len(roots) == 6
    records = []
    for direction in roots:
        assert not p3(direction).contains(0)
        radius2 = -p1(direction) / p3(direction)
        assert radius2 > 0
        u = radius2.sqrt()
        v = direction * u
        records.append(dict(v_over_u=direction.str(18), positive_u=u.str(18),
                            corresponding_v=v.str(18),
                            constant_over_other_coefficients_lower=residual_bound(transfer,left,right,u,v)))
    return dict(mass=mass, real_direction_count=len(roots), signed_solutions=2*len(roots),
                descartes_sextic_cover=cover, directions=records)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--masses', nargs='+')
    parser.add_argument('--bits', type=int, default=1536)
    parser.add_argument('--root-bits', type=int, default=440)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    ctx.prec = args.bits
    masses = args.masses or json.loads((HERE.parent/'jobs/endpoints.json').read_text())['command'][3:-2]
    result = [certify_mass(mass,args.root_bits) for mass in masses]
    args.output.write_text(json.dumps(dict(working_bits=args.bits, root_bits=args.root_bits,
                             unit_zeros_counted_with_multiplicity=4, masses=result), indent=2)+'\n')
