"""Smaller simultaneous rational denominators. Each tuple specifies exact integers."""
from fractions import Fraction

from large import C, ctx, integers, localized, profile, reflected, roots, speed

# n, wall price, comparison slope, then (h00, 1, h11, m, v) times a common denominator.
CASES = [
    (8, "2.80", "0.0234",
     (266790686323618114,
      381129551890883020,
      384538456025802141,
      -212288876452544070,
      0)),
    (10, "2.93", "0.0131",
     (23443394250197551386562078,
      33490563214567930552231540,
      33662846408022752778372713,
      -18661271735819455511679927,
      0)),
    (12, "6.0698", "0.0024",
     (28673183890383153087,
      716829597259578827175,
      851276813327315453367,
      -4093282917580903442764,
      42518318347008038374)),
    (12, "2.9385", "0.0075",
     (149838785577582885262577693901971,
      299677571155165770525155387803942,
      302790780798076486820005633540777,
      -309767589181397135460636115274968,
      5991196505808443086421915929173)),
    (14, "2.9804", "0.005",
     (26951055194111795834351578973637498480419,
      53902110388223591668703157947274996960838,
      54361807748714617555928859840514982436570,
      -55794966188003935277200722404639205606090,
      1266216933643181924709542275624446871677)),
    (16, "3.0322", "0.0031",
     (96992427419886819736565665501880987863397780562173,
      260559896627075078281967908281821566609356136525038,
      262629211311741783742967266668172484919590888208485,
      -371347415424272740824553856862227547900326066414119,
      3788677805068966286458854994810830749436664701649)),
]


def check(n, mu, s, data):
    a, b, d, mass, contact = data
    args = [Fraction(x, b) for x in (a, d, mass, contact)]+[mu, s]
    h, m, fee, price, slope = integers(args)
    K, L, E = reflected(n, h, m, fee=fee)
    tail = localized(n, h, m, fee, price, slope, E)
    cs, norm = profile(K, L)
    assert norm < 2
    vs = [speed(K, L, z, cs)*h[1] for z in roots(n//2, cs)]
    assert all(v > 0 for v in vs)
    assert all(abs(a-c) > 0 for j,a in enumerate(vs) for c in vs[:j])
    print(n, "digits", len(str(b)), "tail", tail, "norm", norm.str(10),
          "minimum", min(vs).str(10), "ratio", (max(vs)/min(vs)).str(9))
    return vs


if __name__ == "__main__":
    ctx.prec = 3200
    for row in CASES:
        check(*row)
