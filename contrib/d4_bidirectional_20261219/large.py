"""Large reflected examples and a sine-window bound for all longer paths."""
from flint import arb
from speeds import speed, roots
from seven import integers, ctx, profile, C, reflected

# n, h00, h11, m, v, mu, s.  Off-diagonal hopping one in both directions.
CASES = [
    (16,
     "0.3722461847561549314190543076537432994551900125690628903788707304763426731628731256957",
     "1.0079418003747077039412456737799176201407259817718105891044272601352748841823636747462",
     "-1.4251902162663262438232342346306163736196122059087037765700233226981762949439262677148",
     "0.0145405254381547847987588911147737144178405201497890203929197534677106337150504005692",
     "3.0322", "0.0031"),
]


def localized(n, h, m, fee, mu, s, E):
    assert fee >= 0 and n > 0 and s > 0 and E+mu+s*(n+4) < 0
    norm = arb(sum(x*x for x in h)).sqrt()
    bound = E-fee-2*norm*(1-(arb.pi()/(n+2)).cos())
    k = 0
    while not bound+mu+s*(k+4) > 0:
        if k != n:
            y = C.fmpq(-mu-s*(k+4))
            rows = C.path(k, h, m, z=y, fee=fee)
            assert all(D > 0 and a < 0 for D, a, _ in rows), k
        k += 1
    return k


def check(n, args):
    h, m, fee, mu, s = integers(args)
    K, L, E = reflected(n, h, m, fee=fee)
    tail = localized(n, h, m, fee, mu, s, E)
    cs, norm = profile(K, L)
    print(n, "E", (E/h[1]).str(14), "tail", tail, "norm", norm.str(12))
    assert norm < arb("0.001")
    vs = [speed(K, L, z, cs)*h[1] for z in roots(n//2, cs)]
    assert len(vs) == (n+2)//4 and all(v > 0 for v in vs)
    assert all(abs(a-b) > 0 for j,a in enumerate(vs) for b in vs[:j])
    print("speeds", *[x.str(10) for x in vs])
    print("ratio", (max(vs)/min(vs)).str(10), "leading c", n//2)


if __name__ == "__main__":
    ctx.prec = 3200
    for n, *args in CASES:
        check(n, args)
