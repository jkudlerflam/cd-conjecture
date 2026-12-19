"""Crossing boundaries and tuning extrema for the fourth-order qutrit family."""
from flint import arb_series
from sixth_interval import P, NAMES, Path, arb, family, poly, wick, closed

q2, c, d, f, h, bare, coeffs = family()


def fifth(name):
    value, = (v[3:] for v in Path(name).read_text().splitlines() if v.startswith("g5 "))
    return arb(value)


g5_scaled = poly([fifth(name)/p for p, name in zip(P[:3],NAMES[:3])])
assert g5_scaled(P[3]**2).overlaps(fifth(NAMES[3])/P[3])


def root(sign):
    a, b = q2(arb(0)), q2(arb(1))-q2(arb(0))
    l, r = h(arb(0)), h(arb(1))-h(arb(0))
    assert c<0 and d<0 and f<0 and a>0 and b>0 and r>0
    v = d*f*b-r*r
    w = d*f*a-2*r*(l+sign*c)
    x = -(l+sign*c)**2
    assert v>0 and x<0
    return ((-w+(w*w-4*v*x).sqrt())/(2*v)).sqrt()


def response(p):
    series = arb_series([p,1],3)
    m, a = coeffs(series)
    cov = closed(m, continuation=True)
    v = wick(a, cov)
    g = -bare(series**2)-v
    return v, g


def isolate(a, b, i, j):
    def target(p):
        return response(p)[i][j]
    assert target(a)<0 and target(b)>0
    for k in range(65):
        mid = (a+b)/2
        x = target(mid)
        if x>0:
            b = mid
        else:
            assert x<0
            a = mid
    return a.union(b)


def main():
    lo, hi = root(1), root(-1)
    print("p0", lo.str(25), "p_pi", hi.str(25))
    left, right = arb(1425)/100000, arb(169)/10000
    assert left<lo and lo<arb(143)/10000
    assert arb(168)/10000<hi and hi<right
    stats = []
    count = 1024
    for i in range(count):
        p = left+arb(2*i+1,1)*(right-left)/(2*count)
        assert 2<h(p*p) and h(p*p)<5
        v, g = response(p)
        g5 = g5_scaled(p*p)*p
        stats.append((v[0],v[1],v[2]*2,g[0],g[2]*2,g5))
    for label, row in zip(("W","W'","W''","g6","g6''","g5"),zip(*stats)):
        print(label, "rounded", min(float(v.lower()) for v in row),
              max(float(v.upper()) for v in row))
    for w, dw, ddw, g, ddg, g5 in stats:
        assert dw>0 and ddw<0 and ddg>0
        assert -66800000<g and g<-66730000 and 50000<g5 and g5<65000
    p_w = isolate(lo,hi,0,0)
    p_g = isolate(lo,hi,1,1)
    assert lo < p_w and p_w < p_g and p_g < hi
    print("Wick zero", p_w.str(22), "g6", response(p_w)[1][0].str(18))
    print("g6 minimum", p_g.str(22), "g6", response(p_g)[1][0].str(18))


if __name__ == "__main__":
    main()
