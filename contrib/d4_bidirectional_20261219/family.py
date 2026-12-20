"""Interval certificates for the reflected two-route examples."""
from fractions import Fraction
from math import lcm

from reflection import C, arb, ctx, pf, reflected

# n, h00, h11, mass, price, slope in units h01=h10=1.
CASES = [
    (8, "0.7", "1.00894421363551228003598719993223",
     "-0.55699925497596194420948574386189", "2.80", "0.0234"),
    (10, "0.7", "1.005144230998775243833653372408238736860593169913",
     "-0.557209850914124403274999944113344997615047072349", "2.93", "0.0131"),
]


def profile(K, L):
    """Recover one copy of each inner coefficient, using reciprocity."""
    r = K.nrows() // 2
    f = pf(K)
    assert abs(f) > 0
    grid = [arb(j) for j in range(1, r//2+1)]
    A = C.arb_mat([[x**k+x**(r-k) if k < r-k else x**k
                    for k in range(1, len(grid)+1)] for x in grid])
    rhs = C.col([pf(K+L*x)/f-1-x**r for x in grid])
    cs = A.solve(rhs).entries()
    norm = sum((2 if k < r-k else 1)*abs(v)
               for k, v in enumerate(cs, 1))
    return cs, norm


def inputs(args):
    ratios = list(map(Fraction, args))
    unit = 2*lcm(*(t.denominator for t in ratios))
    a, d, mass, mu, slope = [int(t*unit) for t in ratios]
    return unit, (a, unit, unit, d), mass, mu, slope


def verify(n, args):
    unit, h, m, mu, slope = inputs(args)
    K, L, E = reflected(n, h, m)
    tail = C.spacing(n, h, m, mu, slope, E)
    cs, norm = profile(K, L)
    assert norm < 1
    print("n", n, "E", (E/unit).str(14), "tail", tail)
    print("inner", *[x.str(10) for x in cs], "norm", norm.str(10))
    return norm


if __name__ == "__main__":
    ctx.prec = 1750
    for n, *args in CASES:
        verify(n, args)
