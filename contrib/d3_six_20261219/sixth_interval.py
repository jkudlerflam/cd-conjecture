"""Four interpolation nodes for all sixth-order tunings in the interval."""
from pathlib import Path
from flint import arb
from sixth_wick_bounds import pure_mass, read, mass, wick, contractions

NAMES = ("sixth_145.txt", "sixth_150.txt", "sixth_bounds.txt", "sixth_160.txt")
P = (arb(145)/10000, arb(15)/1000, arb(1)/64, arb(16)/1000)


def generate():
    from contextlib import redirect_stdout
    from sixth_bounds import small
    pure = {}
    for i in (0, 1, 3):
        with Path(NAMES[i]).open("w") as f, redirect_stdout(f):
            small(P[i], pure)


def closed(z, *, continuation=False):
    c, d, f, h = (z[key] for key in "CDFH")
    b = 2*c*h
    x = (d*f-c*c-h*h)/b
    if not continuation:
        assert -1<x and x<1 and d+f<0 and b<0
    y0 = (((d-f)/2)**2+(h-c)**2).sqrt()
    y1 = -(f+d)/2
    r = (1+x)/(y0+y1)
    alpha, beta = 2*y0*r, b*r*r
    m = alpha/2+beta/3
    n = alpha**2/3+alpha*beta/2+beta**2/5
    sine = (arb(0), 2*r, 4*r*(m-1), 2*r*(3-8*m+4*n))
    cov = {}
    for i in range(6):
        for j in range(i+1,6):
            k = j//2-i//2
            if i%2 == j%2:
                base = 1-x if k == 1 else 1-x*x
                v = base+(-1)**i*(d-f)*sine[k]/2
            else:
                v = -h*sine[k]-c*sine[k+(-1)**i]
            cov[i,j] = v/arb.pi()
            if not continuation:
                assert abs(cov[i,j])<1
    return cov


def poly(values):
    # Newton coefficients in p^2 at the first len(values) nodes.
    a = list(values)
    for j in range(1,len(a)):
        for i in range(len(a)-1,j-1,-1):
            a[i] = (a[i]-a[i-1])/(P[i]**2-P[i-j]**2)

    def at(u):
        v = a[-1]
        for i in range(len(a)-2,-1,-1):
            v = a[i]+(u-P[i]**2)*v
        return v
    return at


def family(verbose=False):
    z, rows = zip(*(read(name) for name in NAMES))
    extra = pure_mass()
    for p, name, s, data in zip(P, NAMES, z, rows):
        assert arb(next(t[2:] for t in Path(name).read_text().splitlines()
                        if t.startswith("p "))).overlaps(p)
        if not verbose:
            continue
        c = closed(s)
        assert all(c[w].overlaps(v) for w,v in contractions(s).items())
        term = wick(data,c)
        print("node", p.str(12), "Wick", term.str(16),
              "g6*", (-(mass(data)+extra+term)).str(20))
    q2 = poly([s["q"]**2 for s in z[:2]])
    c0 = z[0]["C"]
    h = poly([s["H"] for s in z[:2]])
    d, f = [z[0][key]/(P[0]*z[0]["q"]) for key in "DF"]
    bare = poly([mass(v)+extra for v in rows])
    quartic = {}
    for w in rows[0]:
        if len(w) == 4:
            quartic[w] = poly([v[w]/(p*s["q"] if sum(w)%2 else 1)
                               for p,s,v in zip(P,z,rows)])

    def coeffs(p):
        u = p**2
        r = p*q2(u).sqrt()
        return dict(C=c0, D=d*r, F=f*r, H=h(u)), {
            w:a(u)*(r if sum(w)%2 else 1) for w,a in quartic.items()}

    for p, s, v in zip(P,z,rows):
        m, a = coeffs(p)
        assert all(m[key].overlaps(s[key]) for key in m)
        assert all(a[w].overlaps(v[w]) for w in a)
    return q2, c0, d, f, h, bare, coeffs


def test():
    *_, bare, coeffs = family(verbose=True)
    values = []
    count = 1024
    for i in range(count):
        p = P[0]+(P[3]-P[0])*arb(2*i+1,1)/(2*count)
        m, a = coeffs(p)
        delta = wick(a,closed(m))
        g = -bare(p**2)-delta
        assert 1500<delta and delta<23900 and -66782800<g and g<-66763200
        values.append((delta,g))
    for name, seq in zip(("Wick","g6*"),zip(*values)):
        print(name, "extrema rounded for display",
              min(float(t.lower()) for t in seq),max(float(t.upper()) for t in seq))


if __name__ == "__main__":
    import sys
    if "--generate" in sys.argv:
        generate()
    test()
