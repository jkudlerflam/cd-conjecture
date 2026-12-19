"""Sixth-order verified coefficients on two and three gaps."""
from functools import reduce
from itertools import combinations
from fifth_bounds import Refined, compute, mass, average, arb, acb, np, ZERO
from bounds import energies, ground


def row(c, p, q, params):
    m = c.terms(p, q, True, sixth=params)
    print("gaps", c.j, "largest radius", f"{c.worst:.2e}", flush=True)
    out = c.bilinear(m)
    for w in combinations(range(2*c.j), 4):
        op = -reduce(np.matmul, (c.ops[i] for i in w))
        key = tuple(i-2*(w[0]//2) for i in w)
        out[key] = out.get(key, ZERO)+average(op@m)
    if c.j == 3:
        assert average(-acb(0, 1)*reduce(np.matmul, c.ops)@m).contains(0)
    return out


def small(p=arb(1)/64, pure_rows=None):
    energies.update({i:ground(i) for i in (1, 7)})
    clusters = Refined(2), Refined(3)
    if pure_rows is None:
        pure_rows = {}

    def delta(q):
        y, = compute(clusters, p, arb(q), False)
        return y[1, 2]-y[0, 3]

    h = delta(0)
    q = (-h/(delta(1)-h)).sqrt()
    m3, m4, sx, m5, dy = compute(clusters, p, q)
    g3 = -m3[0, 1]
    g4 = m4[1, 4]-m4[0, 1]+(sx[0, 1]-sx[1, 4])*g3
    g5 = -mass({w:m5[w]+g3*dy[w]-g4*sx[w] for w in m5})
    for name, z in zip(("p","q","g3","g4","g5"), (p,q,g3,g4,g5)):
        print(name, z.str(34), flush=True)
    for name, w in zip("CDFH", ((1,4), (1,3), (0,2), (0,3))):
        print(name, (m4[w]-g3*sx[w]).str(34), flush=True)
    data = {}
    for c, weight, pure_weight in zip(clusters, (-1, 1), (1, -2)):
        actual = row(c, p, q, (g3,g4,g5))
        if c.j not in pure_rows:
            pure_rows[c.j] = row(c, ZERO, ZERO, (ZERO,)*3)
        pure = pure_rows[c.j]
        for w, v in actual.items():
            if len(w) == 4:
                assert pure[w].contains(0)
            data[w] = data.get(w, ZERO)+v*weight+pure_weight*pure[w]
    for w, v in sorted(data.items()):
        assert v.is_finite() and v.rad()<arb("1e-12")
        print("".join(map(str, w)), v.str(34))
    print("small", mass({w:v for w,v in data.items() if len(w)==2}).str(34))
    return q, data


if __name__ == "__main__":
    small()
