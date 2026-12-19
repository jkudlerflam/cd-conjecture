"""Check the signed one-particle matrices, Wick split and (148) on 12 sites."""
import numpy as np


def fields(n):
    z = np.diag([1, -1])
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    head = np.eye(1)
    out = []
    for j in range(n // 2):
        for s in (x, y):
            out.append(np.kron(np.kron(head, s), np.eye(2**(n//2-1-j))))
        head = np.kron(head, z)
    return np.array(out)


def check(tau, sign):
    n = 12
    z = 4 / np.pi**2
    u = fields(n)
    h = np.zeros_like(u[0])
    d = np.zeros((n, n), complex)
    for j in range(n):
        k = (j + 1) % n
        a = (tau*(-1)**j-sign*z) * (-1 if k == 0 else 1)
        h += 1j*a*(u[j] @ u[k])
        d[j, k] += 2j*a
        d[k, j] -= 2j*a
    en, vec = np.linalg.eigh(d)
    k = 2*np.pi*(np.arange(n//2) + .5)/n
    want = 4*np.hypot(z*np.sin(k), tau*np.cos(k))
    assert np.allclose(en[n//2:], np.sort(want), atol=1e-12, rtol=0)
    g = np.linalg.eigh(h)[1][:, 0]
    c = np.random.default_rng(617).normal(size=4)
    triples = []
    for j, coef in enumerate(c, 4):
        triples += [(1j*coef, j, j-3, j-2), (-1j*coef, j, j+2, j+3)]

    def cubic(v):
        return sum(a*(v[j] @ v[k] @ v[l]) for a, j, k, l in triples)

    def term(eta, t):
        vals = (eta*en > 0)*np.exp(-t*abs(en))
        s = (vec*vals) @ vec.conj().T
        return cubic((s.T @ u.reshape(n, -1)).reshape(u.shape))

    cov = np.stack([m @ g for m in u], axis=1)
    cov = cov.conj().T @ cov
    linear = sum(a*(cov[j,k]*u[l]-cov[j,l]*u[k]+cov[k,l]*u[j])
                 for a,j,k,l in triples)
    rem = cubic(u)-linear-term(1, 0)-term(-1, 0)
    assert np.linalg.norm(rem @ g) < 1e-12
    assert np.linalg.norm(rem - rem.conj().T) < 1e-12
    for eta in (-1, 1):
        t, dt = .7, 1e-5
        op = term(eta, t)
        assert np.linalg.norm(op.conj().T - term(-eta, t)) < 1e-12
        der = (term(eta, t+dt)-term(eta, t-dt))/(2*dt)
        assert np.linalg.norm(der+eta*(h @ op-op @ h)) < 1e-8


if __name__ == "__main__":
    for tau in (-.14, 0., .073):
        for sign in (-1, 1):
            check(tau, sign)
    print("6 detuned spectra and Wick splits agree to 1e-12")
    print("12 decaying cubic evolution equations agree to 1e-8")
