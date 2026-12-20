"""Certified leading chiral charges six and seven on four-state sites."""
from fractions import Fraction
from math import lcm

from family import C, ctx, profile, reflected

# n, h00, h11, mass, endpoint price, wall price, comparison slope.
# Use h01=h10=1. Each string specifies an exact rational number.
CASES = [
    (12, "0.7",
     "1.00468480261249879201501527534742051851691560479391537105066590784",
     "-0.5603021110884879589065419872207202004726460062521631166811468628",
     "0.01232814729730894666141030860951831589717488754031863156753012365",
     "3", "0.0084"),
    (14, "0.7",
     "1.0035266838416359878562044522502303341537332570939338261170243645801311415108328147869",
     "-0.5608496580800657921538427247522344896938732728140021971040438000114271019336206823873",
     "0.0141148769302929025740928272788182219275225832811581343240045698757179908881853878587",
     "3.0484", "0.0055"),
]


def integers(args):
    ratios = list(map(Fraction, args))
    unit = 130*lcm(*(x.denominator for x in ratios))
    a, d, m, fee, mu, s = [int(x*unit) for x in ratios]
    return (a, unit, unit, d), m, fee, mu, s


def verify(n, args):
    h, m, fee, mu, s = integers(args)
    assert h[0]*h[-1] != h[1]*h[2] and fee > 0
    K, L, E = reflected(n, h, m, fee=fee)
    cs, norm = profile(K, L)
    assert norm < C.fmpq(1, 250)
    tail = C.spacing(n, h, m, mu, s, E, fee=fee)
    print("n", n, "E", (E/h[1]).str(14), "tail", tail)
    print("inner", *[x.str(10) for x in cs], "norm", norm.str(10))
    print("certified leading c", n//2)


if __name__ == "__main__":
    ctx.prec = 2450
    for n, *args in CASES:
        verify(n, args)
