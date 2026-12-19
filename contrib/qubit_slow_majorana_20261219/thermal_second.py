"""Thermal second coefficient by Wick contraction and exact kernel weights."""
import math
import numpy as np
from scipy.integrate import quad
from thermal import thermal, critical, pi
from second import kernel


def weights(N):
    out = [0.5]
    for j in range(1, N):
        out.append(2/(pi*(2*j-1))-out[-1])
    out[0] -= 1/pi
    return np.array(out)


def connected(L, tau, z, theta, offset=0):
    # Antiperiodic boundary for L divisible by four. Use the two
    # momentum components k and k+pi, with k in (0,pi).
    k = np.arange(1, L, 2)*pi/L
    s = tau*np.sin(k)
    c = z*np.cos(k)
    r = np.hypot(s, c)
    f = np.tanh(2*r/theta)/r if r.any() else np.full_like(r, 2/theta)
    # Matrix of <x_i x_j> in momentum basis is I + tanh(H_1/theta).
    a, b = -s*f, 1j*c*f

    def cov(i, j):
        return np.mean(np.exp(1j*k*(i-j))*(
            1+a+(-1.)**(i-j)*(1-a)+(-1.)**j*b+(-1.)**i*b.conj()))/2

    def term(i, n):
        j = i+n
        return cov(i, j)*cov(i+1, j+1)-cov(i, j+1)*cov(i+1, j)
    d = (1j*(cov(0, 1)-cov(1, 2))/2).real
    vals = np.array([sum(term(i, n) for i in range(offset, offset+2))/2
                     for n in range(L//4)])
    assert max(abs(vals.imag)) < 1e-12
    return d, vals.real


def evaluate(L, tau, theta):
    _, z, _ = thermal(tau, theta)
    d, rows = connected(L, tau, z, theta)
    assert abs(d-z*pi/2) < 1e-9
    alt = d*d/pi*(math.log(4/d)-0.5) if z > 0 else 0.
    coefs = weights(len(rows))
    coefs[1:] *= 2
    fl = (coefs*(-1.)**np.arange(len(rows))) @ rows
    return np.array([z, alt, fl, alt+fl])


if __name__ == '__main__':
    for n, coeff in enumerate(weights(10)):
        test = quad(lambda v: kernel(v)*math.cos(n*v)/pi, 0, pi,
                    epsabs=1e-13, epsrel=1e-13)[0]
        assert abs(test-coeff) < 1e-12
    print("tau theta z alt fluct total")
    for tau in (0., 0.2, 0.5):
        for frac in (0.5, 0.99, 1.01, 2.):
            theta = frac*critical(tau)
            small, large = [evaluate(L, tau, theta) for L in (256, 512)]
            assert max(abs(small-large)) < 1e-9
            print(f"{tau:.3f} {theta:.9f}", *(f"{z:.10f}" for z in large))
    print("tau=0 excess above critical value divided by eta*log(1/eta)")
    for eta in [1e-2, 1e-4, 1e-6, 1e-8]:
        c = evaluate(256, 0., 2/pi-eta)[-1]
        print("%.0e %.10f" % (eta, (c-weights(1)[0])/(-eta*math.log(eta))))
    print("limiting ratio %.10f" % 0.25)
