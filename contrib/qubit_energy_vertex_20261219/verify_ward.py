"""Check individual left and right rows independently on dense states."""
import numpy as np
from ward_scan import scan
from verify import dense, pauli, Z


def test(p):
    L = 14
    m = Z.MPS.random(L, p, 19, np.random.default_rng(872+p))
    m.schmidt_form()
    psi = dense(m)
    W = np.zeros((2, L))
    W[:, 2:5] = [[.1, .5, .4], [.3, -.1, .6]]
    a, b, l, r, check = scan(m, W, 1, False)
    def local(i, w):
        return pauli(psi, i, w)
    def obs(j):
        return np.stack([-.5*local(j, 'Z'),
                         sum(local(i, 'XY')-local(i, 'YX') for i in [j-1, j])/4,
                         sum(local(i, 'XX')+local(i, 'YY') for i in [j-1, j])/4,
                         (local(j-1, 'XIY')-local(j-1, 'YIX'))/2])
    o = np.zeros((L, 4, len(psi)), complex)
    for i in range(1, L-1):
        o[i] = obs(i)
    err = check
    for x, w, y, js in [(a, W, r, range(8, 13)), (b, W[:, ::-1], l, range(1, 6))]:
        u = np.einsum('ij,jab->iab', w, o).reshape(8, -1)
        err = max(err, np.max(abs(x-u@psi.conj())))
        for j in js:
            want = (u-np.outer(x, psi)).conj()@o[j].T
            err = max(err, np.max(abs(y[j]-want)))
    print(p, "max error", f"{err:.3g}")
    assert err < 2e-12


if __name__ == "__main__":
    for p in [0, 1]:
        test(p)
