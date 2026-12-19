"""Dense open-chain check including connected three-point subtractions."""
import numpy as np
from vertex import Z, vertex, weight, MAT
from test import dense
from flux import flux


def pauli(x, i, word):
    n = (len(x)-1).bit_length()
    y = x.reshape((2,)*n)
    for j, p in enumerate(word):
        y = np.moveaxis(np.tensordot(MAT[p], y, axes=(1, i+j)), 0, i+j)
    return y.ravel()


def test(p,measure=vertex):
    L = 14
    m = Z.MPS.random(L, p, 19, np.random.default_rng(781+p))
    m.schmidt_form()
    psi = dense(m)
    W = np.zeros((2, L))
    W[:, 1:4] = [[.1, .5, .4], [.3, -.1, .6]]
    bonds, (a, b, c, h, v), check = measure(m, W, False)

    def obs(W):
        out = []
        for weights in W:
            z = np.zeros((4, len(psi)), complex)
            for j in np.flatnonzero(weights):
                def local(i, w):
                    return pauli(psi, i, w)
                def sym(w):
                    return local(j-1, w)+local(j, w)
                z += weights[j]*np.stack([
                    -.5*local(j, 'Z'), (sym('XY')-sym('YX'))/4, (sym('XX')+sym('YY'))/4,
                    (local(j-1, 'XIY')-local(j-1, 'YIX'))/2])
            out.extend(z)
        mat = np.stack(out)
        mu = mat@psi.conj()
        return mu, mat-np.outer(mu, psi)

    a0, x = obs(W)
    b0, y = obs(W[:, ::-1])
    corr = x.conj()@y.T
    err = max(check, np.max(abs(a-a0)), np.max(abs(b-b0)), np.max(abs(corr-c)))
    for j, i in enumerate(bonds):
        def term(s, i):
            return (19/32*pauli(s, i, 'XY')+13/32*pauli(s, i, 'YX')+pauli(s, i, 'ZZ')
                    -1.783/2*(pauli(s, i, 'Z')+pauli(s, i+1, 'Z')))
        def energy(s):
            if measure is vertex:
                return term(s,i)
            return 1j*(term(term(s,i),i-1)-term(term(s,i-1),i))
        h0 = np.vdot(psi, energy(psi))
        est = x.conj()@np.stack([energy(s) for s in y]).T-h0*corr
        err = max(err, abs(h0-h[j]), np.max(abs(est-v[j])))
    assert err < 2e-12
    print("parity", p, "bonds", bonds, "worst abs error", f"{err:.4g}")


if __name__ == '__main__':
    for L in (128, 256):
        xs, w, W = weight(L)
        np.testing.assert_allclose(W@np.arange(L), xs)
        np.testing.assert_allclose(W.sum(axis=1), 1.)
    for p in (0, 1):
        test(p)
        test(p,flux)
