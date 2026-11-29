"""Exact full-Fock quartic reconstruction and norm enclosure at finite conversion."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).parent/"finite"))
from rational_conversion import Carrier


def gram(left, right):
    return sum(sum(x*y for x, y in zip(row, right[key]))
               for key, row in left.items() if key in right)


def integer_blocks(carrier, masks):
    """K_(2m) times den^(2m+1); the literal endpoint weight is removed."""
    columns = [carrier.source(mask) for mask in masks]
    result = []
    for _ in range(2):
        columns = [carrier.convert(carrier.apply_r(v)) for v in columns]
        images = [carrier.apply_r(v) for v in columns]
        block = [[-gram(v, rv) for rv in images] for v in columns]
        assert block == [list(row) for row in zip(*block)]
        result.append(block)
    return result


def apply_fermion_pair(mask, orbitals, remove):
    """Return the new occupation and the physical Jordan-Wigner prefix sign."""
    sign = 1
    for i in orbitals:
        bit = 1 << i
        if bool(mask & bit) != remove:
            return None
        if (mask & (bit-1)).bit_count() % 2:
            sign = -sign
        mask ^= bit
    return mask, sign


def normal_order_lift(kernel, orbitals, masks):
    index = {mask:i for i, mask in enumerate(masks)}
    out = [[0]*len(masks) for _ in masks]
    for col, mask in enumerate(masks):
        for a, annihilate in enumerate(orbitals):
            first = apply_fermion_pair(mask, annihilate, True)
            if first is None:
                continue
            for b, create in enumerate(orbitals):
                second = apply_fermion_pair(first[0], reversed(create), False)
                if second:
                    out[index[second[0]]][col] += first[1]*second[1]*kernel[b][a]
    return out


def remove_quadratic(block, vacuum, one_body, masks):
    linear = normal_order_lift(one_body, [(i,) for i in range(len(one_body))], masks)
    return [[x-y-vacuum*(i == j) for j, (x,y) in enumerate(zip(ar, br))]
            for i, (ar, br) in enumerate(zip(block, linear))]


def analyze(n, conversions):
    carrier = Carrier(n)
    modes = 2*n
    by_number = [[mask for mask in range(1 << modes) if mask.bit_count() == q]
                 for q in range(modes+1)]
    pair_orbitals = [tuple(i for i in range(modes) if mask & (1 << i))
                     for mask in by_number[2]]
    records = []
    constants, hopping, pair_kernel = None, None, None
    diag_lower, row_upper = 0, 0
    k4_den = carrier.den**5
    for q,masks in enumerate(by_number):
        blocks = integer_blocks(carrier, masks)
        if q == 0:
            constants = [v[0][0] for v in blocks]
        if q == 1:
            hopping = [[[x-constants[k]*(i == j) for j,x in enumerate(row)]
                        for i,row in enumerate(blocks[k])] for k in range(2)]
        if q < 2:
            continue
        gaussian_error, quartic = [remove_quadratic(a, c, h, masks)
                                   for a,c,h in zip(blocks,constants,hopping)]
        assert not any(x for row in gaussian_error for x in row)
        if q == 2:
            pair_kernel = quartic
        assert quartic == normal_order_lift(pair_kernel, pair_orbitals, masks)
        diag = max(abs(row[i]) for i,row in enumerate(quartic))
        row_bound = max(sum(map(abs,row)) for row in quartic)
        diag_lower, row_upper = max(diag_lower,diag), max(row_upper,row_bound)
        records.append(dict(occupation=q, dimension=len(masks),
                            diagonal_lower=str(F(diag,k4_den)), row_upper=str(F(row_bound,k4_den))))
    lower,upper = F(diag_lower,k4_den), F(row_upper,k4_den)
    # The active two-head gap exceeds 3/4 (n=3) or 1/2 (n=4).
    gap = F(3,4) if n==3 else F(1,2)
    finite = []
    for g in conversions:
        assert 0 < abs(g) < gap/2
        tail = 2*g**4*(2/gap)**6/(gap-2*abs(g))
        low, high = max(F(0), g*g*lower-modes*tail), g*g*upper+modes*tail
        finite.append(dict(g=str(g), lower=str(low), upper=str(high),
                           lower_decimal=float(low), upper_decimal=float(high)))
    return dict(n=n, payload_states=1<<modes, leading_exactly_quadratic=True,
                next_coefficient_exactly_quadratic_plus_quartic=True,
                norm_units="t0 after scaling by the indicated g^2",
                quartic_norm_bounds=[str(lower), str(upper)],
                quartic_norm_decimal=[float(lower),float(upper)],
                finite_g_full_nonquadratic_bounds=finite, sectors=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    args = parser.parse_args()
    cases = [(3,[".0001",".001",".003",".01"]),
             (4,[".000001",".000003",".00001",".00003",".0001",".001"])]
    result = [analyze(n,list(map(F,gs))) for n,gs in cases]
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print([(v["n"],v["payload_states"],v["quartic_norm_decimal"]) for v in result])
