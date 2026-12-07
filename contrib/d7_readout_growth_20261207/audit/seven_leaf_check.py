"""Independently check the hardest reported leaf in each seven-bit cover chart.

Evaluate the first two normalized harmonics by traces on the algebraic W
clock. Subdivide a reported leaf if its direct trace enclosure needs it.
The input contains the five sample boxes from the full projective cover.
"""
from fractions import Fraction as F
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

from harmonic_box import CONTRIB, HERE, PRIOR, clock_generators, digest, scalar, square
from certify import hopping, lower_decimal


def trace_coefficients(data):
    inv_t = hopping(7, scalar(data["mass"])).inv()
    t = hopping(7, scalar(data["mass"]))
    b = clock_generators(7)
    m0 = sum((scalar(data[key])*b[i] for i,key in enumerate(("mu","eta","Re_kappaL","Re_kappaR"))),
             b[0]*0)
    x = [acb_mat(inv_t*m0), acb_mat(inv_t*b[4]), acb(0,1)*acb_mat(inv_t*b[5]),
         acb(0,1)*acb_mat(inv_t*b[6])]
    first = [a.trace() for a in x]
    second = {(i,j): (first[i]*first[j]-(x[i]*x[j]).trace())/(2 if i==j else 1)
              for i in range(4) for j in range(i+1)}
    second[0,0] += (inv_t*t.transpose()).trace()
    return first, second


def inspect(name, leaf, first, second):
    # The fixed massive point has degree fourteen. Twelve unit roots leave
    # an unrestricted reciprocal pair. The j=2 bound uses 79 and 12.
    assert leaf["harmonic"] == 5
    coord = {"positive_WR1": (0,1), "negative_WR1": (0,-1),
             "imaginary_LL": (1,1), "imaginary_RR": (2,1)}
    start = [tuple(map(F, ends)) for ends in leaf["bounds"]]
    work, checked, depth_max, least = [(start, 0)], 0, 0, None
    while work:
        box, depth = work.pop()
        y = [scalar(a).union(scalar(b)) for a,b in box]
        h = arb(1)
        if name != "central":
            axis, fixed = coord[name]
            h, y[axis] = y[axis], arb(fixed)
        vars = [h]+y
        a1 = sum(v*m for v,m in zip(vars, first))
        a2 = sum(m*(square(vars[i]) if i==j else vars[i]*vars[j])
                 for (i,j),m in second.items())
        upper = (12*abs(a1).upper()*h.upper() + 79*square(h).upper()).upper()
        ratio = (abs(a2).lower()/upper).lower()
        if ratio > 1:
            checked += 1
            depth_max = max(depth, depth_max)
            least = ratio if least is None or ratio < least else least
            continue
        assert depth < 20
        axis = max(range(3), key=lambda i: box[i][1]-box[i][0])
        a,b = box[axis]
        for interval in ((a,(a+b)/2), ((a+b)/2,b)):
            part = box[:]
            part[axis] = interval
            work.append((part, depth+1))
    return {"full_sample_leaf_verified": True, "direct_trace_cover_leaves": checked,
            "maximum_additional_depth": depth_max, "inequality_violation_ratio_lower": lower_decimal(least)}


def main():
    ctx.prec = 512
    source = HERE.parent/"continuation/exclude_seven.json"
    data = json.loads(source.read_text())
    first, second = trace_coefficients(data["fixed_real_controls"])
    checks = {k: inspect(k, chart["sample_hard_leaf"], first, second)
              for k, chart in data["charts"].items()}
    output = {"precision_bits": ctx.prec, "scope": "Five full sample leaves; the continuation verifier owns entire charts.",
              "sources_sha256": {str(p.relative_to(CONTRIB)): digest(p) for p in
                                 (source, Path(__file__).resolve(), HERE/"physical_wr1.py",
                                  HERE/"harmonic_box.py", PRIOR/"certify.py")}, "charts": checks}
    print(json.dumps(output,indent=2))


if __name__ == "__main__":
    main()
