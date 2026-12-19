"""Two columns suffice for the pure four-gap contribution to the pi mass."""
from fifth_bounds import Refined, arb, acb, np, adj
from bounds import energies, ground
from time import monotonic


def pure_bounds(n=4):
    start = monotonic()
    energies.update({i:ground(i) for i in (1, 7)})
    c = Refined(n)
    c.worst = 0.
    # i L R is +1 on the even vector in this ground basis.
    assert (acb(0,1)*c.ops[0]@c.ops[1])[0,0].real > arb("0.99")
    flip = sum((-1)**i*c.ops[2*i][:, 0] for i in range(n))/arb(n).sqrt()
    initial = np.column_stack((c.P[:,0], c.P@flip))

    def adjacent(s):
        for k in c.steps:
            yield tuple(i+j for i,j in zip(s,k))

    def advance(data):
        return sorted({s for z in data for s in adjacent(z)})

    def diag(x, y):
        return np.array([sum((v.conjugate()*w).real for v,w in zip(a,b))
                         for a,b in zip(x.T,y.T)], dtype=object)

    def checkpoint(name):
        print(name, "max radius", f"{c.worst:.2e}", "seconds",
              int(monotonic()-start), flush=True)

    x = {s:c.inverse_column(s, initial) for s in c.steps}
    e = -sum(diag(initial, v) for v in x.values())
    a = sum(diag(v, v) for v in x.values())
    assert e[0].overlaps(e[1]) and a[0].overlaps(a[1])
    e2, nx = e[0], a[0]
    checkpoint("first")
    z = {}
    m4 = -e2*a
    for s in advance(x):
        q = -sum(x[k] for k in adjacent(s) if k in x)
        z[s] = c.inverse_column(s, q)
        m4 -= diag(q, z[s])
    checkpoint("second")
    m6 = -sum(diag(v, v) for v in z.values())*e2-m4*nx
    for index, s in enumerate(advance(z)):
        q = -sum(z[k] for k in adjacent(s) if k in z)
        if s in x:
            q += x[s]*e2
        v = c.inverse_column(s, q)
        m6 -= diag(q, v)
        if index%10 == 9:
            checkpoint(f"third-{index+1}")
    value = (m6[0]-m6[1])*n/2
    checkpoint("final")
    print("mass", value.str(30), flush=True)
    assert value.is_finite() and value.rad() < arb("0.001")
    return value


if __name__ == "__main__":
    pure_bounds()
