"""Projected spin grids, self-inverse modes and a coincident-root trace."""
from itertools import product
from math import pi
import numpy as np


def path(n):
    a = np.eye(n, k=1)
    return a-a.T


def h(k, T):
    n = len(T)
    z = np.exp(1j*k)
    zero = np.zeros_like(T)
    return 2j*np.block([[z*T-z.conjugate()*T.T, zero], [zero, path(n)]])


def pf(A):
    if len(A) == 0:
        return 1.
    return sum((-1)**(j+1)*A[0, j] *
               pf(np.delete(np.delete(A, [0, j], 0), [0, j], 1))
               for j in range(1, len(A)))


def sea(J, T, parity):
    n = len(T)
    eps = 1-parity  # 0 periodic, 1 antiperiodic
    sign = 1
    eigs = []
    for a in range(eps, 2*J, 2):
        symbol = h(pi*a/J, T)
        e = np.linalg.eigvalsh(symbol)
        eigs.extend(e)
        if a in (0, J):
            sign *= (-1)**(n//2)*np.sign(pf(symbol.imag))
        elif a < J:
            sign *= (-1)**(int((e < 0).sum())-n)
    energies = np.sort(eigs)[n*J:]
    if min(abs(energies)) < 1e-10:
        sign = 1
    elif J % 2 == 0:
        assert sign == (-1)**(n*J//4)
    return energies, sign


def literal(J, T):
    n = len(T)
    I = np.eye(2)
    X, Y, Z = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])

    def tensor(parts):
        a = 1.
        for b in parts:
            a = np.kron(a, b)
        return a
    one = np.eye(2**n)
    alpha = [tensor([Z]*i+[X]+[I]*(n-i-1)) for i in range(n)]
    P = tensor([Z]*n)
    inside = -sum(tensor([I]*i+[X, Y]+[I]*(n-i-2)) for i in range(n-1))
    out = np.zeros((2**(n*J),)*2, complex)
    for a in range(J):
        parts = [one]*J
        parts[a] = inside
        out += tensor(parts)
        for i, j in product(range(n), repeat=2):
            parts[a], parts[(a+1) % J] = alpha[i], 1j*P@alpha[j]
            out += T[i, j]*tensor(parts)
    return out


def check():
    rng = np.random.default_rng(854)
    worst = 0.
    count = 0
    for n in (2, 4):
        for g in [0., 0.3, -0.3]:
            T = np.eye(n)+g*rng.standard_normal((n, n))
            for J in range(2, 1+10//n):
                H = literal(J, T)
                for parity in [0, 1]:
                    mask = np.array([i.bit_count() % 2 == parity for i in range(len(H))])
                    assert np.max(abs(H[mask][:, ~mask])) == 0
                    exact = np.linalg.eigvalsh(H[mask][:, mask])
                    e, sign = sea(J, T, parity)
                    expect = [sum(z*e)-sum(e)/2 for z in product([0, 1], repeat=n*J)
                              if (-1)**sum(z) == (-1)**parity*sign]
                    worst = max(worst, max(abs(exact-np.sort(expect))))
                    count += 1
    assert worst < 1e-10
    print(count, 'spin sectors, maximum absolute error', f'{worst:.3g}')


def trace():
    # T=I_2, |slope|=4 at four crossings, one beta mode of cost 2 per cell.
    a = .17
    U = 16
    z = np.exp(-2*pi*4*a)
    m = np.arange(1, 50)
    ns = .5*np.exp(a*pi*U/24)*sum(np.prod(1+s*z**(m-.5))**4 for s in [-1, 1])
    ramond = 2*np.exp(-a*pi*U/12)*np.prod(1+z**m)**4
    for J in (16, 32, 64, 128, 256, 512, 1024):
        values = []
        for parity in (0, 1):
            e, sign = sea(J, np.eye(2), parity)
            offset = J*(-sum(e)/2 + J*(4/pi+1))
            w = np.exp(-a*J*e)
            values.append(.5*np.exp(-a*offset) *
                          (np.prod(1+w) + (-1)**parity*sign*np.prod(1-w)))
        err = max(abs(np.array(values)-[ns, ramond]))
        print(f'{J:4}  {values[0]:.8f} {values[1]:.8f}  max trace error {err:.4g}')
    assert err < 1e-5


if __name__ == '__main__':
    check()
    trace()
