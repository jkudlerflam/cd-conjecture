"""Combine verified open coefficients and enclose the sea contraction."""
from itertools import combinations
from pathlib import Path
from flint import acb, arb, ctx

ctx.prec = 192


def pure_mass():
    key, val = Path("sixth_pure_bounds.txt").read_text().splitlines()[-1].split(" ", 1)
    assert key == "mass"
    return arb(val)


def read(name):
    symbols, data = {}, {}
    for line in Path(name).read_text().splitlines():
        key, val = line.split(" ", 1)
        if key in ("q","C","D","F","H","small"):
            symbols[key] = arb(val)
        elif key.isdecimal():
            data[tuple(map(int, key))] = arb(val)
    assert set(data) == {w for n in (2,4) for w in combinations(range(6),n) if w[0]<2}
    return symbols, data


def mass(data):
    return sum(v*(-1)**(w[1]//2+w[0]) for w, v in data.items()
               if len(w)==2 and sum(w)%2)


def contractions(z):
    c, d, f, h = (z[key] for key in "CDFH")
    k0 = ((d*f-c*c-h*h)/(2*c*h)).acos()
    assert 0 < k0 and k0 < arb.pi() and d+f<0 and c*h<0

    def amplitude(k, analytic):
        return (((f-d)/2)**2+h*h+c*c+2*h*c*k.cos()).sqrt(analytic=analytic)

    sine = {}
    for j in (1,2,3):
        val = acb.integral(lambda k, a:(k*j).sin()/amplitude(k, a),
                           k0, arb.pi(), abs_tol=arb("1e-27"), rel_tol=arb("1e-27"))
        assert val.imag.contains(0)
        sine[j] = val.real
    sine[0] = arb(0)
    cov = {}
    for i, j in combinations(range(6),2):
        r = j//2-i//2
        if i%2 == j%2:
            a = (1-(r*k0).cos())/r
            a += (-1)**i*(d-f)*sine[r]/2
        else:
            a = -h*sine[r]-c*sine[r+(-1)**i]
        cov[i,j] = a/arb.pi()
        assert abs(cov[i,j])<1 and cov[i,j].rad()<arb("1e-20")
    return cov


def wick(data, cov):
    value = arb(0)
    for w, v in data.items():
        if len(w) != 4:
            continue
        for a, b in combinations(range(4),2):
            i, j = w[a], w[b]
            if (i+j)%2:
                rest = w[:a]+w[a+1:b]+w[b+1:]
                value += v*cov[rest]*(-1)**(a+b-1+i+j//2-i//2)
    return value


def main():
    z, data = read("sixth_bounds.txt")
    bare = mass(data)
    assert bare.overlaps(z["small"])
    bare += pure_mass()
    cov = contractions(z)
    for w, v in cov.items():
        if w[0]<2:
            print(w, v.str(22))
    delta = wick(data, cov)
    g6 = -(bare+delta)
    print("direct mass", bare.str(26))
    print("Wick contribution", delta.str(26))
    print("g6*", g6.str(26))
    assert 20734<delta and delta<20735
    assert -66770950<g6 and g6<-66770949 and g6.rad()<arb("1e-15")


if __name__ == "__main__":
    main()
