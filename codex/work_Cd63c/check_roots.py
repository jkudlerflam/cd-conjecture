"""Compare the real counting equation in PROOF.md with spin matrices."""
import numpy as np
from scipy.optimize import root
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh

pi = np.pi


def parameters(g, p):
    # theta_1, theta_4 and first derivatives, nome exp(-2p).
    def theta(z):
        j = np.arange(20)
        k = 2*j+1
        w = 2*(-1.)**j*np.exp(-2*p*(j+.5)**2)
        v = 2*(-1.)**j*np.exp(-2*p*j**2)
        return (w @ np.sin(k*z), v @ np.cos(2*j*z)-1,
                (k*w) @ np.cos(k*z), -(2*j*v) @ np.sin(2*j*z))
    h, b, dh, db = theta(g)
    _, b0, dh0, _ = theta(0.)
    m = (dh0/b0)/(h/b)
    c = (dh/h-db/b)/2
    const = (dh/h+db/b)/2
    r2 = (h/b)**2
    return m*(1+r2)/2, m*(1-r2)/2, c, const


def phase(x, a, period, derivative=False):
    # Sum the line primitives relative to 0. x is at most one period.
    y = np.asarray(x)[..., None]
    offsets = period*np.arange(-35, 36)
    if derivative:
        r = np.exp(-2*np.abs(y+offsets))
        return np.sum(2*r*np.sin(a)/(1+r*r-2*r*np.cos(a)), axis=-1)/pi
    return np.sum(np.arctan(np.tanh(y+offsets)/np.tan(a/2)) -
                  np.arctan(np.tanh(offsets)/np.tan(a/2)), axis=-1)/pi


def counting_roots(n, g, p):
    m = n if n % 2 else n//2
    t = 2*p if n % 2 else p
    levels = np.arange(m) - (m-1)/2
    x = levels*t/m
    for h in np.linspace(pi/2, g, 9):
        def residual(v):
            return (n*phase(v, h, p) -
                    phase(v[:, None]-v, 2*h, t).sum(1) - levels)
        out = root(residual, x, tol=1.e-12)
        x = out.x
        assert np.max(np.abs(residual(x))) < 1.e-9, (n,g,p,x)
        assert np.all(np.diff(x) > 0) and np.max(np.abs(x)) < t/2
    return x


def counting_energy(n, g, p):
    x = counting_roots(n, g, p)
    t = 2*p if n % 2 else p
    const = parameters(g,p)[-1]
    return n*const - 2*pi*np.sum(phase(x, g, t, True))


def spin(n, a, b, c):
    # Full spin space of the stoquastic bond. Both parities included.
    s = np.arange(1 << n)
    diag = np.zeros(s.size)
    mat = csr_matrix((s.size, s.size))
    for j in range(n):
        k = (j+1) % n
        zz = 1 - 2*(((s >> j) ^ (s >> k)) & 1)
        diag += c*zz
        mat += csr_matrix((-a + b*zz, (s, s ^ (1 << j) ^ (1 << k))),
                          shape=mat.shape)
    return eigsh(mat + diags(diag), k=1, which='SA',
                 v0=np.ones(s.size), return_eigenvectors=False, tol=1.e-13)[0]


def main():
    count = 0
    biggest = (0., None)
    for p in (0.9, 2.4, 7.):
        for g in (0.24, 1., pi/2, 1.85, 2.6, 2.95):
            a, b, c, _ = parameters(g,p)
            for n in range(2, 13):
                if n % 2 and g < pi/2:
                    continue
                er = counting_energy(n,g,p)
                ed = spin(n,a,b,c)
                err = abs(er-ed)/(a+b)
                if err > biggest[0]:
                    biggest = (err,(n,g,p))
                count += 1
                assert err < 1.e-8, (n,g,p,er,ed)
    print(f'{count} energies, max error / M = {biggest[0]:.4g} at {biggest[1]}')

if __name__ == '__main__':
    main()
