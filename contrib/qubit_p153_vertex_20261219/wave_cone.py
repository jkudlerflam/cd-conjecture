"""Exact array-angle and cancellation tests on the qubit wave equation."""
from flint import arb, ctx
from wave import dataset, BRANCHES
from wave_bounds import norm, mat


def row(key, rank):
    w, data = dataset(key, rank)
    Q, R = map(mat, data[-2:])
    c = sum(x*y for x, y in zip(Q.entries(), R.entries()))/(norm(Q)*norm(R))
    assert 0 < c < 1
    eps = ((1-c)/2).sqrt()
    v = (norm(Q)/norm(R)).sqrt()
    print(key, w, "cosine", c.str(9), "correction", eps.str(9), "v", v.str(9))
    sine = (1-c*c).sqrt()
    for den in (0, 20, 10):
        e = 1/arb(den) if den else arb(0)
        delta = sine*(1-2*e*e)-c*2*e*(1-e*e).sqrt()
        assert e < eps and delta > 0
        speeds = []
        for k in (arb(11)/10, arb(5)/4, arb(3)/2, arb(2)):
            s = delta/(k*k-1).sqrt()
            speeds.append((s+(1+s*s).sqrt()).str(8))
        print("error", float(e), "ratio thresholds", *speeds)


if __name__ == "__main__":
    ctx.prec = 192
    for label in BRANCHES:
        for r in (1, 2):
            row(label, r)
