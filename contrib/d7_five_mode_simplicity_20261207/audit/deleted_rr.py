"""Independent fourth-harmonic obstruction for the specified deleted RR face."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from flint import acb, arb, ctx

from stability import CONTRIB, center_data, scalar


def trace_polynomials(t, center, generators):
    """A_j of det(I+uX+u^2Y) for j=0..3, as centered quadrature polynomials."""
    inv = t.inv()
    y = inv*t.transpose()
    xs = [inv*matrix for matrix in (center,*generators)]
    tr = [x.trace() for x in xs]
    xx = [[x1*x2 for x2 in xs] for x1 in xs]
    t2 = [[a.trace() for a in row] for row in xx]

    def exponent(*indices):
        return tuple(indices.count(i) for i in range(1,5))

    p = [defaultdict(lambda: acb(0)) for _ in range(4)]
    p[0][exponent()] = acb(1)
    p[2][exponent()] = y.trace()
    for i, x in enumerate(xs):
        p[1][exponent(i)] += tr[i]
        p[3][exponent(i)] += tr[i]*y.trace()-(x*y).trace()
    for i,j in product(range(5),repeat=2):
        p[2][exponent(i,j)] += (tr[i]*tr[j]-t2[i][j])/2
    for i,j,k in product(range(5),repeat=3):
        p[3][exponent(i,j,k)] += (tr[i]*tr[j]*tr[k]-3*tr[i]*t2[j][k]
                                     +2*(xx[i][j]*xs[k]).trace())/6
    # Three independent normalized displacements in [-1,1]. Collect their
    # contributions to each coefficient of the unbounded fourth variable.
    enclosure = []
    for j, poly in enumerate(p):
        row = []
        for k in range(j+1):
            c = poly.get((0,0,0,k), acb(0))
            rem = [x for powers,x in poly.items() if powers[3]==k and any(powers[:3])]
            row.append(c+acb(arb(0,sum(abs(x.real).upper() for x in rem)),
                             arb(0,sum(abs(x.imag).upper() for x in rem))))
        enclosure.append(row)
    return enclosure


def check(radius):
    source = CONTRIB/"d7_seven_bit_retuning_20261203"/"witnesses"/"five_modes.json"
    d = json.loads(source.read_text())
    d["kappaR"] = ["0","0"]
    m,bg,t,_ = center_data(d)
    width = scalar(radius)
    polynomials = trace_polynomials(t,m,[width*bg[j] for j in (0,1,2)]+[bg[3]])
    # Conjugation covers either sign of t=Im kappaL. Homogenize all four
    # trace polynomials to degree three on t=s/(1-s), 0<=s<=1.
    queue = [(F(0),F(1),0)]
    leaves = Counter()
    fractions = []
    while queue:
        l,h,depth = queue.pop()
        s = scalar(l).union(scalar(h))
        v = scalar(1-h).union(scalar(1-l))
        weights = [s**k*v**(3-k) for k in range(4)]
        a = [abs(sum(w*c for w,c in zip(weights,row))) for row in polynomials]
        upper = 10*a[2].upper()+146*a[1].upper()+1130*a[0].upper()
        if a[3] > upper:
            leaves[depth] += 1
            fractions.append((upper/a[3]).upper())
        else:
            if depth>=32:
                raise ArithmeticError(f"projective interval unresolved between {l} and {h}")
            middle = (l+h)/2
            queue.extend([(l,middle,depth+1),(middle,h,depth+1)])
    assert sum(F(v,2**j) for j,v in leaves.items())==1
    coordinates = [F(d["mu"])+F(d["eta"]),F(d["mu"]),F(d["kappaL"][0])]
    return dict(mass=d["mass"], kappaR=["0","0"], other_real_coordinates=["uL","uR","Re kappaL"],
                centers=list(map(str,coordinates)), independent_real_halfwidth=str(radius),
                Im_kappaL="all real", covered_projective_s_interval=["0","1"],
                precision_bits=ctx.prec, leaves_by_depth=dict(sorted(leaves.items())),
                necessary_ceiling_over_actual_A3_upper=max(fractions).str(14),
                maximum_unit_roots_counted_with_multiplicity=8)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--radius",type=F,default=F("0.001"))
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    ctx.prec=384
    result=json.dumps(check(args.radius),indent=2)+"\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result,end="")
