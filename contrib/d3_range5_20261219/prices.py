"""Exact prices and interval check with potentials on the source ends."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

path = Path(__file__).resolve().parents[1] / "d4_range3_20261219" / "certify.py"
spec = spec_from_file_location("far", path)
far = module_from_spec(spec)
spec.loader.exec_module(far)


def price(n, eta):
    def f(d):
        # Exchange the coordinate paths. Source (d,0) becomes (0,d).
        return far.pair(d, -eta)[d, d]

    a, b, c = (f(j) for j in (n-1, n, n+1))
    slack = 2*b-a-c
    kappa = c-a
    assert kappa > 0 and slack > 0
    return 2*b-(n+7)*kappa, kappa, slack


def test(n, eta):
    assert 0 < eta <= far.fmpq(1, 16)
    # With the paths exchanged the transform profiles transpose.
    t = far.transfer(n, -eta).transpose()
    ps = far.pivots(t)
    assert len(ps) == n
    nu, kappa, slack = price(n, eta)
    print("n", n, "eta", eta, "positive pivots", len(ps),
          "last", ps[-1].str(6), flush=True)
    print("nu", far.arb(nu).str(45), "slope", far.arb(kappa).str(7),
          "slack", far.arb(slack).str(7), flush=True)


if __name__ == "__main__":
    far.ctx.prec = 1024
    for n in range(2, 18, 2):
        test(n, far.fmpq(1, 2**(3*n+2)))
