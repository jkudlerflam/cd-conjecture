"""Absolute cell-momentum slopes in the order-lambda-squared coefficient."""
from flint import arb, acb, acb_mat
from family import pf, profile, reflected, CASES as SMALL, inputs
from seven import CASES, integers, ctx


def roots(r, cs):
    """Half of each nonreal conjugate pair, plus the odd-degree real root."""
    def value(x):
        return (r*x).cos()*2+sum((1 if 2*j == r else 2)*b*((r-2*j)*x).cos()
                                 for j, b in enumerate(cs, 1))

    pi = arb.pi()
    for j in range(r//2):
        a, b = j*pi/r, (j+1)*pi/r
        for _ in range(384):
            mid = (a+b)/2
            f = value(mid)*(-1)**j
            if f > 0:
                a = mid
            elif f < 0:
                b = mid
            else:
                break
        assert value(a)*value(b) < 0
        x = a.union(b)
        yield acb((2*x).cos(), (2*x).sin())
    if r % 2:
        yield acb(-1)


def speed(K, L, z, cs):
    n = K.nrows()
    r = n//2
    dp = r*z**(r-1)
    for j, b in enumerate(cs, 1):
        dp += j*z**(j-1)*b
        if 2*j != r:
            dp += (r-j)*z**(r-j-1)*b
    M = acb_mat(K)+acb_mat(L)*z
    total = arb(0)
    for i in range(n):
        for j in range(i):
            ids = [s for s in range(n) if s != i and s != j]
            U = acb_mat([[M[s,t] for t in ids] for s in ids])
            total += abs(pf(U))**2
    assert total > 0
    return 64*abs(dp*pf(K))/(121*total.sqrt())


def compute(n, h, m, fee=0):
    K, L, _ = reflected(n, h, m, fee=fee)
    cs, norm = profile(K, L)
    assert norm < 1
    vs = []
    for z in roots(n//2, cs):
        v = speed(K, L, z, cs)*h[1]
        print(n, z.real.str(9), v.str(12), flush=True)
        assert v > 0
        vs.append(v)
    assert all(abs(a-b)>0 for j,a in enumerate(vs) for b in vs[:j])
    ratio = max(vs)/min(vs)
    assert ratio < (arb("1.004") if n == 12 else arb("1.0005"))
    print("ratio", ratio.str(12), flush=True)
    return vs


if __name__ == "__main__":
    ctx.prec = 2800
    for n, *args in SMALL:
        _, h, m, *_ = inputs(args)
        compute(n, h, m)
    for n, *args in CASES:
        h, m, fee, *_ = integers(args)
        compute(n, h, m, fee)
