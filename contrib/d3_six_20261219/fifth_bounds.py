"""Verified fifth-order qutrit coefficients, using refined trial solves."""
from flint import ctx, arb, acb
ctx.prec = 256
from bounds import Proof, E, frob, adj, average, ball, np

ZERO = arb(0)


def sym(x):
    return x+adj(x)


class Refined(Proof):
    def inverse_column(self, s, source):
        _, diag, gap = self.layout(s)
        p = self.P
        rhs = source if any(s) else source-p@(adj(p)@source)
        v = ball(self.resolvent(s, source.astype(complex)))
        for step in range(5):
            defect = self.spin(s, v, "XY")+diag*v-rhs
            if not any(s):
                defect += p@(adj(p)@v)
            if step != 4:
                v -= ball(self.resolvent(s, defect.astype(complex), regular=True))
        norm = sum(abs(z).upper()**2 for z in defect.flat).sqrt()
        r = (norm/gap).upper()
        assert r.is_finite()
        self.worst = max(self.worst, float(r))
        h = arb(0, r)
        return v+acb(h, h)

    def bilinear(self, m):
        data = {}
        for i, a in enumerate(self.ops):
            for j in range(i+1, 2*self.j):
                key = (i%2, j-2*(i//2))
                coeff = average((acb(0, 1)*a@self.ops[j])@m)
                data[key] = data.get(key, ZERO)+coeff
        return data

    def terms(self, p, q, full, sixth=None):
        self.worst = 0.
        g2 = -p**2
        v, o = self.P, self.zero

        def w(s, x):
            return (x*self.diag)*p+self.spin(s, x, "XX")*q

        def y(s, x):
            return self.spin(s, x, "YX")

        def apply_u(data):
            out = {}
            for s, f in data.items():
                a = w(s, f)-f*e1
                out[s] = out[s]+a if s in out else a
                for k in self.steps:
                    z = tuple(i+j for i, j in zip(s, k))
                    out[z] = out[z]+f if z in out else f
            return out

        def inner(a, b):
            return sum(adj(x)@b[s] for s, x in a.items() if s in b)

        def solve(data):
            return {s:self.inverse_column(s, f) for s, f in data.items()}

        e1 = average(adj(v)@w(o, v))
        first = apply_u({o:v})
        x = solve(first)
        yv = y(o, v)
        ty = adj(v)@yv
        e2 = average(ty*g2-inner(first, x))
        ux = apply_u(x)
        sx = sym(adj(x[o])@yv)
        m3 = inner(x, ux)-sx*g2
        source = {s:-f for s, f in ux.items()}
        source[o] += yv*g2-v*e2
        z = solve(source)
        yx = {s:y(s, f) for s, f in x.items()}
        gx = {s:yx[s]*g2-f*e2 for s, f in x.items()}
        m4 = inner(x, gx)-inner(source, z)
        if not full:
            return [self.bilinear(m4)]
        nx = inner(x, x)
        if sixth is not None:
            g3, g4, g5 = sixth
            m3 += ty*g3
            m4 += ty*g4-sx*g3
            source3 = {s:-f for s,f in apply_u(z).items()}
            for s, a in gx.items():
                source3[s] -= a
            source3[o] += yv*g3
            m6 = (-sx*g5+(inner(x,yx)-sym(adj(z[o])@yv))*g4
                  +sym(inner(yx,z))*g3
                  -sym(nx@m4)/2-sym(sym(inner(x,z))@m3)/2)
            for s, a in z.items():
                m6 += adj(a)@(y(s,a)*g2-a*e2)
            for s, a in source3.items():
                m6 -= adj(a)@self.inverse_column(s,a)
            return m6
        m5 = sym(inner(gx, z))+inner(z, apply_u(z))-sym(nx@m3)/2
        dy = inner(x, yx)-sym(adj(z[o])@yv)-sym(nx@ty)/2
        return [self.bilinear(k) for k in (m3, m4, sx, m5, dy)]


def compute(clusters, p, q, full=True):
    left, right = (c.terms(p, q, full) for c in clusters)
    print("residual upper bounds for 2 and 3 gaps",
          *(f"{c.worst:.2e}" for c in clusters), flush=True)
    return [{key:y[key]-x.get(key, ZERO) for key in y} for x, y in zip(left, right)]


def mass(data):
    return sum(v*(-1)**(j//2+i) for (i, j), v in data.items() if (i+j)%2)


def evaluate(clusters, p, q):
    m3, m4, sx, m5, dy = compute(clusters, p, q)
    local = (0, 1)
    g3 = -m3[local]
    g4 = m4[1, 4]-m4[local]+(sx[local]-sx[1, 4])*g3
    fifth = {w:m5[w]+g3*dy[w]-g4*sx[w] for w in m5}
    g5 = -mass(fifth)
    print("p q", p.str(15), q.str(20))
    print("g3 g4 g5", *(x.str(20) for x in [g3, g4, g5]), flush=True)
    return g5


def exact_family():
    clusters = (Refined(2), Refined(3))
    def delta(p, q):
        row, = compute(clusters, p, q, False)
        return row[1, 2]-row[0, 3]
    mid = arb(1)/64
    c = delta(ZERO, ZERO)
    h = delta(mid, ZERO)
    v = delta(mid, arb(1))-h
    assert c<0 and h<0 and v>0
    print("B-H coefficients", *(x.str(20) for x in (c, (h-c)*4096, v)), flush=True)
    points = [mid, arb(145)/10000, arb(16)/1000]
    values = []
    for p in points:
        q = (-(c+(h-c)*(64*p)**2)/v).sqrt()
        values.append(evaluate(clusters, p, q))
    # g5 / p has degree at most two in p^2 along this family.
    def bound(p):
        a = ZERO
        for i, t in enumerate(points):
            b = values[i]/t
            for j, z in enumerate(points):
                if i != j:
                    b *= (p**2-z**2)/(t**2-z**2)
            a += b
        return p*a
    lower, upper = [], []
    for i in range(2048):
        p = points[1]+arb(2*i+1, 1)*(points[2]-points[1])/4096
        g = bound(p)
        lower.append(float(g.lower()))
        upper.append(float(g.upper()))
        assert 40000 < g and g < 80000
    print("range rounded for display", min(lower), max(upper))
    assert 58260 < values[0] and values[0] < 58261


if __name__ == "__main__":
    exact_family()
