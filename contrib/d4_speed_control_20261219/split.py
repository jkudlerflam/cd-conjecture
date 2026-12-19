"""Compress the added data term and certify all n positive momenta."""
from pathlib import Path
import json
from math import prod
from flint import arb, arb_mat, arb_poly, ctx
from verify import C, CENTERS, WALL
from signed import determinant, params
from speeds import DJOINT, zero

# First prime tests the path. Others give the pair action and an inversion.
WITNESS = {
    6: (113, (163,3), (163,47), (101,89)),
    8: (179, (113,82), (107,78), (167,36)),
    10: (109, (271,133), (229,18), (173,143)),
    12: (151, (409,43), (433,288), (241,17)),
}


def denominator(n):
    _, *w = WITNESS[n]
    return 1+prod(p for p, _ in w)*10**{6:26, 8:38, 10:54, 12:76}[n]


def skew(n, h, mass, field, energy):
    rev = C.path(n, h, mass, field, True)
    D, A, V = rev[0]
    hist = []
    p = 2*A(energy)/D.derivative()(energy)
    C.frame(n, h, energy, rev, [a(energy)/A(energy) for a in V], history=hist)
    assert len(hist) == n+1 and (p*sum(w for w, _ in hist)-1).contains(0)
    Y = arb_mat(n, n)
    for j, (w, T) in enumerate(hist):
        K = arb_mat(n, n)
        for i in range(1, n):
            if j != i:
                K[i-1, i], K[i, i-1] = 1, -1
        R = arb_mat([[T[i+1, k+1] for k in range(n)] for i in range(n)])
        Y += R.transpose()*K*R*(p*w)
    assert all(t.contains(0) for t in (Y+Y.transpose()).entries())
    return Y


def polys(B, A):
    n = B.nrows()
    nodes, values = [], []
    for i in range(2, n+3):
        z = arb(i)
        nodes.append((z+1/z)/2)
        p = (B*z-B.transpose()*(1/z)+A).charpoly()
        f = (-1)**(n//2)*arb(2)**(-n)
        values.append([f*p[0], 4*f*p[1]/(z-1/z)])
    T = arb_mat([[y**i for i in range(n+1)] for y in nodes]).solve(arb_mat(values))
    assert T[n, 1].contains(0) and T[n-1, 1].contains(0)
    return arb_poly([T[i, 0] for i in range(n+1)]), arb_poly([T[i, 1] for i in range(n-1)])


def example(n):
    data = json.loads(Path(__file__).with_name("examples.json").read_text())[str(n)]
    base = 2*abs(data[0])
    h = tuple(2*a for a in data[:4])
    m, field, gap = (2*v for v in data[4:])
    B, energy = C.transfer(n, h, m, field, wall_gap=gap, wall_weight=WALL[n])
    Y = skew(n, h, m, field, energy)
    joint = DJOINT if n <= 8 else determinant(params()[0])
    return B*base, Y, arb(joint)


def check(n, model=example, denom=denominator):
    B, Y, joint = model(n)
    t = arb(1)/denom(n)
    Q, D = polys(B, Y*t)
    assert Q.degree() == n
    pos = [arb(0)]
    for a in CENTERS[n]:
        if n % 4 or len(pos) > 1:
            pos.append((pos[-1]+a)/2)
        pos.append(arb(a))
    grid = [-x.sqrt() for x in reversed(pos+[arb(1)])]+[x.sqrt() for x in pos[1:]+[arb(1)]]
    assert len(grid) == n+1
    assert all(Q(x)*Q(y) < 0 for x, y in zip(grid, grid[1:]))
    roots = [zero(Q, x, y) for x, y in zip(grid, grid[1:])]
    speeds = [8*joint*abs(Q.derivative()(r)/D(r)) for r in roots]
    assert all(v.rel_accuracy_bits() > 90 and v > 0 for v in speeds)
    assert all(not (x+y).contains(0) for x in roots for y in roots)
    ratio = max(speeds)/min(speeds)
    print('n', n, 't = 1 /', denom(n))
    print('min |xi+xj|', min(abs(x+y) for x in roots for y in roots).str(12))
    print('min speed', min(speeds).str(14), 'ratio', ratio.str(15))
    assert 1 < ratio < arb('1.00006')
    return speeds


if __name__ == '__main__':
    ctx.prec = 2536
    for n in WITNESS:
        check(n)
