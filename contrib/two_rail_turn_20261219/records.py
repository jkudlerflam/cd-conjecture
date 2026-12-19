"""Tomography of the channel from arbitrary two-species source density matrices."""
import numpy as np
from check import literal

I, X, Y, Z = np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])
species = [I, X, Y, Z]


def test(n, g):
    d = 2**n
    P = np.diag([(-1)**j.bit_count() for j in range(d)])
    alpha = []
    for j in range(n):
        a = np.zeros((d, d))
        for x in range(d):
            a[x ^ (1 << j), x] = (-1)**((x % (1 << j)).bit_count())
        alpha.append(a)
    dual = [1j*P@a for a in alpha]
    left = [[np.eye(d)], [P], dual, alpha]
    right = [[np.eye(d)], alpha, [P], dual]
    raw = literal(n, g, all_species=True)
    widths = np.zeros((4, 4))
    residual = 0.
    for i, l in enumerate(species):
        for j, r in enumerate(species):
            mat = np.einsum("ba,axby->xy", np.kron(l, r)/4, raw)
            coefs = []
            for a in left[i]:
                for b in right[j]:
                    term = np.kron(a, b)
                    coeff = np.vdot(term, mat).real/(d*d)
                    coefs.append(abs(coeff))
                    mat -= coeff*term
            widths[i, j] = min(coefs)
            residual = max(residual, abs(mat).max())
    print("n", n, "g", g, "max residual", f"{residual:.4g}")
    print(np.array2string(widths, precision=5))
    assert residual < 1e-14 and widths.min() > 100*residual


if __name__ == '__main__':
    for n in [2, 3]:
        test(n, .8)
