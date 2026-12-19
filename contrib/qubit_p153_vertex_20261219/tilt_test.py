"""Direct nonreciprocal matrix checks including both ends of each speed band."""
import numpy as np
from flint import arb
from cheb import controls, N
from math import comb
from tilt import prepare
from tilt_bound import elevation, check_ops, float_ops
from folded import model, normalize, transform
from reciprocal import as_ball, mid
from reference import archived


def run(L, rows, average):
    task = prepare(L, rows, average)
    T = arb(1)/3
    x = controls(L, average, T)
    H = elevation(x[:, :, 9:])*arb(task[2][1])
    w = normalize(rows)
    rng = np.random.default_rng(153+L)
    R = rng.normal(size=(36, 4, 4))
    worst = 0.
    for upper, v in [(False, .069), (True, .138)]:
        sign = 1 if upper else -1
        D = elevation(x[:, :, :9], 1+sign*T)
        coeff = np.concatenate((D, H*arb(v)), axis=1)
        Q = check_ops(coeff, as_ball(R))
        np.testing.assert_allclose(mid(Q), float_ops(mid(coeff), R), atol=1.e-11)
        for i in (0, 1):
            for u in (0., .2, .7, 1.):
                t = (-1)**i*u*float(T)
                b = np.array([comb(N, j)*u**j*(1-u)**(N-j) for j in range(N+1)])
                z = b@mid(Q).reshape(2, N+1, 64)[i]
                d = 1+sign*abs(t)
                a = rng.normal(size=8)
                z = (a@z.reshape(8, 8)@a)/d
                logs = [[np.log(v/d*np.sqrt(1-t*t)), np.log((1+t)/(1-t))]]
                f = a.reshape(2, 4).T/np.sqrt(w[0][0, 0])
                pred = transform(model(L, [f], logs, average), w)[:36]
                direct = np.sum(R*pred)
                worst = max(worst, abs(z-direct)/max(1., abs(direct)))
    assert worst < 1.e-11
    print("L", L, "averaging", average, "worst adjoint check", f"{worst:.6g}")


if __name__ == "__main__":
    run(*archived("even128"), True)
    run(*archived("even256"), False)
