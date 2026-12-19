"""Twelve-bit one-axis signed link without a group field."""
from flint import ctx, fmpq
from direct import direct
from cross import transfer, signs, spacing
from fixed_eight import explicit
from signed import params, determinant, coeff
from tilt import exterior
from twelve import POINTS
import speeds

Q = 2*10**54
H = (Q, 269993018466188478638775218202426173755106109052170822,
     -611732507067872764758912061716229228709856430879260754,
     1116234803068970995179192428280344374602357768940961676)
M = 454362905080968676707986073292942136055101230476743124
G = 27948037163051050390524342033854345578849301927559960
TAU = fmpq(390350717867309103861111935418228117024726748691707,
           25*10**60)
MU = 1683*Q//1000
SLOPE = 691*Q//100000
WEIGHT = fmpq(-27,20)


def run():
    ctx.prec = 1792
    pp, qp = params()
    a, b = map(determinant, (pp, qp))
    assert b < 0 < a
    d0 = 2*coeff(qp, 0, 0)[1]
    print("wall amplitude", (WEIGHT*a/b).sqrt().str(17))
    print("source slope", (-2*TAU*a/d0).str(17))
    print("tau", TAU, "wall gap", G)
    kw = dict(wall_gap=G, wall_weight=WEIGHT)
    B, e = transfer(12, H, M, **kw)
    tail = spacing(12, H, M, MU, SLOPE, e)
    print("energy", (e/Q).str(21), "competitor tail from", tail)
    L, R = exterior(12, H, M, 0, e)
    A = direct(12, H, M, **kw)
    l, r = explicit(12, H, M)
    assert B.overlaps(A) and L.overlaps(l) and R.overlaps(r)
    print("both exterior vectors and ordinary transfer overlap")
    frame = B*Q+L*R.transpose()*TAU
    words = A*Q+l*r.transpose()*TAU
    assert frame.overlaps(words)
    for name, mat in (("frame", frame), ("words", words)):
        vals = signs(mat, POINTS)
        assert all(x*y < 0 for x, y in zip(vals, vals[1:]))
        print(name, " ".join(z.str(9) for z in vals))
    v = speeds.calc(frame, POINTS, joint=a)
    assert all(i == j or x < y or y < x for i,x in enumerate(v) for j,y in enumerate(v))
    print("speed ratio", (max(v)/min(v)).str(14))
    print("twelve simple crossings per slope sign, leading free c = 6")


if __name__ == "__main__":
    run()
