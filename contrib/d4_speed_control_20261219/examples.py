"""Separate simple nodes and enclose their physical speeds."""
import json
from pathlib import Path
from flint import arb, arb_poly, ctx
from verify import CENTERS, PRICE, WALL, C, poly
from direct import direct
from signed import params, determinant
from speeds import DJOINT, zero


def run(n, words=True):
    data = json.loads(Path(__file__).with_name("examples.json").read_text())[str(n)]
    base = abs(data[0])
    h = tuple(2*t for t in data[:4])
    m, field, g = (2*t for t in data[4:])
    base *= 2
    kw = dict(wall_gap=g, wall_weight=WALL[n])
    B, energy = C.transfer(n, h, m, field, **kw)
    price, slope = PRICE[n]
    tail = C.spacing(n, h, m, base*price, base*slope, energy, field)
    assert g > 0 and abs(energy) > 0
    joint = DJOINT if n <= 8 else determinant(params()[0])
    print('n', n, 'tail', tail, 'energy', (energy/base).str(14))
    matrices = [B]
    if words:
        A = direct(n, h, m, field, **kw)
        assert A.overlaps(B)
        matrices.append(A)
    sets = []
    for T in matrices:
        q, d = map(arb_poly, poly(T*base))
        grid = [arb(0)]
        for a in CENTERS[n]:
            if n % 4 or len(grid) > 1:
                grid.append((grid[-1]+a)/2)
            grid.append(arb(a))
        grid.append(arb(1))
        assert len(grid) == n//2+1
        assert all(q(x)*q(y) < 0 for x, y in zip(grid, grid[1:]))
        roots = [zero(q, x, y) for x, y in zip(grid, grid[1:])]
        speeds = [16*joint*x.sqrt()*abs(q.derivative()(x)/d(x)) for x in roots]
        assert all(a.rel_accuracy_bits() > 100 for a in speeds)
        sets.append((roots, speeds))
    roots, speeds = sets[0]
    if words:
        for x, y in zip(roots+speeds, sets[1][0]+sets[1][1]):
            assert x.overlaps(y)
    for x, v in zip(roots, speeds):
        print('k/pi', (x.sqrt().acos()/arb.pi()).str(14), 'speed', v.str(14))
    ratio = max(speeds)/min(speeds)
    print('ratio', ratio.str(15))
    assert 1 < ratio < arb('1.00006')


if __name__ == '__main__':
    ctx.prec = 2304
    for n in (6, 8, 10, 12):
        run(n)
