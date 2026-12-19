"""Explicit split checks with the simplified wall, including angle jets."""
from pathlib import Path
from math import prod
import json
from flint import arb, ctx, fmpq
from quarter_inverse import PRICE, weight, example
from quarter import det
from split import check, skew, C
from bezout import kernel
from independent import load, run
from jets import jet

WALL = {8: fmpq(0), 10: weight, 12: weight}
TESTS = {
    8: (163, (167, 102), (149, 133), (107, 48)),
    10: (193, (311, 121), (239, 130), (269, 78)),
    12: (151, (263, 137), (193, 145), (251, 201)),
}


def denom(n):
    return 1 + prod(p for p, _ in TESTS[n][1:])*10**{8: 43, 10: 61, 12: 78}[n]


def read(n, p):
    return load(n, p, "quarter_split.json", WALL)


def model(n):
    data = json.loads(Path(__file__).with_name('quarter_split.json').read_text())[str(n)]
    base = 2*data[0]
    assert base > 0
    if n == 8:
        assert data[2] == -data[0] and data[6] == data[0]
    if n == 10:
        assert data[5] == 0
    h = tuple(2*a for a in data[:4])
    mass, field, gap = (2*v for v in data[4:])
    price, slope = PRICE[n]
    w = WALL[n]
    wall = fmpq(w.numerator, w.denominator)
    B, E = C.transfer(n, h, mass, field, wall_gap=gap, wall_weight=wall)
    tail = C.spacing(n, h, mass, base*price, base*slope, E, field)
    x = [arb(2*a)/base for a in data]+[arb(wall)]
    assert max(abs(a-b) for a, b in zip(x, example(n))) < arb('1e-14')
    B2, E2 = kernel(n, h, mass, field, wall_gap=gap, wall_weight=wall)
    assert gap > 0 and B2.overlaps(B) and E2.overlaps(E)
    print('n', n, 'spacing tail', tail, 'energy', (E/base).str(13))
    joint = det(0)
    return B*base, skew(n, h, mass, field, E), arb(joint.numerator)/joint.denominator


if __name__ == '__main__':
    ctx.prec = 2944
    for n in TESTS:
        check(n, model, denom)
        run(n, read, TESTS, denom)
        jet(n, read, TESTS, denom)
