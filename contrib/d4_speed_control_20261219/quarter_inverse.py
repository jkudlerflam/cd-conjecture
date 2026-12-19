"""Use unit source magnitudes at eight and the 1,2 source at ten and twelve."""
from pathlib import Path
import json
from flint import arb, ctx, fmpq
from quarter import det
from verify import check, FREE


PRICE = {8: (fmpq(1951, 1000), fmpq(19, 1000)),
         10: (fmpq(333, 200), fmpq(11, 1000)),
         12: (fmpq(3359, 2000), fmpq(7, 1000))}
FREE_Q = {**FREE, 8: [1, 3, 4, 5]}
weight = 4*det(1)/det(0)
assert -2 < weight < -1


def example(n):
    nums = json.loads(Path(__file__).with_name('quarter.json').read_text())[str(n)]
    x = [arb(a)*arb(2)**(-2100) for a in nums]
    assert x[0] == 1 and min(abs(t) for t in x[:4]) > arb('.01')
    if n == 8:
        assert x[2] == -1 and x[6] == 1
        return x+[arb(0)]
    if n == 10:
        assert x[5] == 0
    return x+[arb(weight.numerator)/weight.denominator]


if __name__ == '__main__':
    ctx.prec = 6850
    for n in PRICE:
        check(n, example(n), PRICE, FREE_Q)
