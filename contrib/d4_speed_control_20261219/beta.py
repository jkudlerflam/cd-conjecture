"""Tune the second Majorana chain and certify the nine-mode speed ratio."""
import json
from math import prod
from pathlib import Path

from flint import arb, arb_mat, ctx

from quarter_split import C, check, denom, model, det


def probabilities(n, h, mass, field):
    z = C.intervals(C.path(n, h, mass, field)[-1][0])[0]
    rev = C.path(n, h, mass, field, True)
    D, A, V = rev[0]
    hist = []
    scale = 2*A(z)/D.derivative()(z)
    C.frame(n, h, z, rev, [a(z)/A(z) for a in V], history=hist)
    p = [scale*w for w, _ in hist]
    assert len(p) == n+1 and all(0 < x < 1 for x in p)
    assert (sum(p)-1).contains(0)
    return p


def critical(p):
    """Return a/e and the velocity per e at the positive transition."""
    d = [1-x for x in p]
    m = (len(d)-1)//2
    odd = prod(d[1::2])
    even = prod(d[2:-1:2])
    link = odd/even
    tune = link*49/(4*arb(2).sqrt()*d[0]*d[-1])
    M = arb_mat(m, m)
    for i in range(m):
        M[i, i] = d[2*i+1]
        if i:
            M[i, i-1] = -d[2*i]
    M[0, m-1] = M[0, m-1]-link
    assert M.det().contains(0)
    def minor(i, j):
        return arb_mat([[M[u, v] for v in range(m) if v != j]
                        for u in range(m) if u != i]).det() if m > 1 else arb(1)
    adj = sum(minor(i, j)**2 for i in range(m) for j in range(m)).sqrt()
    assert tune > 0 and adj > 0
    return tune, 2*odd/adj


def example():
    n = 8
    active = check(n, model, denom)
    row = json.loads(Path(__file__).with_name('quarter_split.json').read_text())[str(n)]
    p = probabilities(n, tuple(2*x for x in row[:4]), 2*row[4], 2*row[5])
    tune, speed = critical(p)
    print('a/e', tune.str(15), 'v/e', speed.str(15))
    joint = det(0)
    tied = 2*arb(joint.numerator)/joint.denominator/denom(n)
    target = arb('8.7134e-40')
    for e in [tied, target/speed]:
        a, v = tune*e, speed*e
        assert all(x.rel_accuracy_bits() > 128 for x in (e, a, v))
        print('e', e.str(15), 'a', a.str(15), 'v', v.str(15))
        ratio = max(active+[v])/min(active+[v])
        print('overall ratio', ratio.str(15))
        alpha = arb.pi()/12*sum(1/x for x in active)
        total = alpha+arb.pi()/(12*v)
        print('D_alpha', alpha.str(14), 'D_total', total.str(14))
        if e.contains(tied):
            assert v < min(active)
        else:
            assert min(active) < v < max(active) and ratio < arb('1.00006')


if __name__ == '__main__':
    ctx.prec = 2944
    example()
