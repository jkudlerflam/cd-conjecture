"""Compare a coherent physical heat return with the interior recorded block."""

import sys
from pathlib import Path
from functools import reduce
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import expm_multiply

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "edge_readout_20261219"))
from check import leg

I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])


def tensor(xs):
    return reduce(np.kron, xs)


def operators(n, left):
    return np.array([tensor([Z]*j+[X]+[I]*(n-1-j)) if left else
                     -tensor([I]*j+[Y]+[Z]*(n-1-j)) for j in range(n)])


def guard():
    u = np.zeros((4, 4))
    u[0, 0] = np.sqrt(.5)
    u[2, 3] = u[3, 1] = .5
    return u


def heat(n, left, t, time):
    h, v = leg(n, left)
    d = 2**n
    # Reorder the terminal bits so the first tape bit is the first factor.
    ids = [int(f"{i:0{n}b}"[::-1], 2) + (s+2*n*left)*d for s in range(2) for i in range(d)]
    rhs = np.zeros((h.shape[0], 2*d), complex)
    rhs[ids] = np.eye(2*d)
    a = expm_multiply(-time*csc_matrix(h+t*v), rhs)[ids]
    return a.reshape(2, d, 2, d).transpose(0, 2, 1, 3)


def test(n, time, t):
    d = 2**(n-4)
    u = guard()
    l, r = heat(n, True, t, time), heat(n, False, t, time)
    # Trace the two outer half guards. Contract the inner ones together.
    ll = np.einsum("px,abpiqxjr->abiqjr", u.T@u, l.reshape(2, 2, 4, d, 4, 4, d, 4))
    rr = np.einsum("px,abqiprjx->abqirj", u@u.T, r.reshape(2, 2, 4, d, 4, 4, d, 4))
    data = .5*np.einsum("qk,rh,abiqjr,abkmho->imjo", u, u, ll, rr, optimize=True)
    data = data.reshape(d*d, d*d)
    base = data - np.trace(data)*np.eye(d*d)/(d*d)

    def recorded(h, left):
        z = .5*(h[0, 0] - h[1, 1])
        full = operators(n, left)
        coeff = np.einsum("nij,ji->n", full, z)/2**n
        return np.einsum("n,nij->ij", coeff[2:-2], operators(n-4, left))

    expect = np.kron(recorded(l, True), recorded(r, False)) / 4
    err = np.linalg.norm(base - expect)/np.linalg.norm(expect)
    full_err = np.linalg.norm(base - expect)/np.linalg.norm(data)
    assert full_err < 1e-13 and err < 5e-5, (n, time, t, err)
    print(n, time, t, f"{np.linalg.norm(expect):.7g}", f"{err:.3g}", f"{full_err:.3g}")


if __name__ == "__main__":
    print("physical-bits time read payload-norm rel-payload rel-full")
    for n in (5, 6):
        for time in (2., 3., 5., 8.):
            test(n, time, .49)
