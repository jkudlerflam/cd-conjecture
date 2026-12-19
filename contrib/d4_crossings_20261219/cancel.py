"""Ball verification of the one-group-change obstruction, including interfering moves."""
import sys

import numpy as np
from flint import acb, acb_mat, arb, ctx
from scipy.linalg import eigh, svd


def balls(a):
    return np.asarray(acb_mat(a.tolist()).tolist(), dtype=object)


def adj(a):
    return a.conjugate().swapaxes(-1, -2)


def inverse(a):
    return np.array(acb_mat(a.tolist()).inv().tolist(), dtype=object)


def equations(cost, angle):
    """Coefficients of all local tests, including their dependence on the wall cost."""
    I = balls(np.eye(2))
    I4 = np.kron(I, I)
    root = acb(arb(2).sqrt())
    basis = I4[:, [0, 3]]
    wall = (I4[:, [0, 2]]+I4[:, [3, 1]])/root
    head = I4[:, [1, 2]]
    other = (I4[:, [0, 2]]-I4[:, [3, 1]])/root
    # P basis ordered 00,11. Q and 1-Q use the two X-X sign combinations.
    z = acb(1, 1)/(2*root) if angle else acb(0)
    h = np.array([[acb(1), z], [z.conjugate(), acb(1)]], dtype=object)
    D = basis@h@adj(basis)
    F = wall@adj(wall)*cost
    A, B, T = [], [], []
    # Use better-conditioned coordinates on the 16-dimensional quotient.
    # Any nonsingular change suffices. Check the chosen one in balls.
    I2 = np.eye(2)
    cols = []
    for row in np.eye(4):
        site = row.reshape(2, 2)
        x = floats(h@adj(basis))@np.kron(I2, site)
        y = float(cost)*floats(adj(wall))@np.kron(site, I2)
        cols.append(np.r_[x.ravel(), y.ravel(), np.zeros(4)])
    G = np.asarray(cols).T
    selected = [*range(8), 9, 11, 13, 15, 16, 17, 18, 19]
    gram = np.eye(20)-G@np.linalg.solve(adj(G)@G, adj(G))
    ev, u = eigh(gram[np.ix_(selected, selected)])
    frame = balls(u/np.sqrt(ev))
    assert abs(acb_mat(frame.tolist()).det()) > 0
    for v in frame.T:
        A.append(basis@v[:8].reshape(2, 4))
        B.append(wall@v[8:12].reshape(2, 2)@I4[[1, 3], :])
        T.append(v[12:].reshape(2, 2))
    A, B, T = map(np.array, [A, B, T])
    K = np.kron
    V = K(A, I)+K(I, B)+K(I, K(T, I))
    G = K(D, I)+K(I, F)
    bulk = adj(V)[:, None]@(inverse(G)@V)
    left = bulk.reshape(16, 16, 4, 2, 4, 2).trace(axis1=3, axis2=5)/2
    rem = bulk-K(left, I)
    right = rem.reshape(16, 16, 2, 4, 2, 4).trace(axis1=2, axis2=4)/2
    interior = rem-K(I, right)

    # Last two data bits, then an allowed XY.
    L = K(I4, head)
    src = K(V, I)@L
    r = adj(L)@K(bulk, I)@L-adj(src)[:, None]@(inverse(K(G, I)+K(I4, D))@src)
    endpoint = left-adj(A)[:, None]@(basis@inverse(h)@adj(basis)@A)
    r += adj(L)@K(I, K(endpoint, I))@L
    r -= K(I4, r.reshape(16, 16, 4, 2, 4, 2).trace(axis1=2, axis2=4)/4)

    # An allowed YX, then the first two data bits.
    L = K(other, I4)
    src = K(I, V)@L
    l = adj(L)@K(I, bulk)@L-adj(src)[:, None]@(inverse(K(I, G)+K(F, I4))@src)
    endpoint = right-adj(B)[:, None]@B/cost
    l += adj(L)@K(I, K(endpoint, I))@L
    l -= K(l.reshape(16, 16, 2, 4, 2, 4).trace(axis1=3, axis2=5)/4, I4)
    return np.concatenate([v.reshape(256, -1) for v in (interior, r, l)], axis=1).T


def flip(B):
    return B.reshape(16, 16, 16, 16).transpose(1, 0, 2, 3).reshape(256, 256)


a, b = np.triu_indices(16)
mult = np.where(a == b, 1., np.sqrt(2.))
idx = np.empty((16, 16), int)
idx[a, b] = idx[b, a] = np.arange(136)


def lift(A):
    M = A/mult[:, None]/mult[None, :]
    return M[idx[:, :, None, None], idx[None, None, :, :]].transpose(0, 2, 1, 3).reshape(256, 256)


def compress(T, exact=False):
    R = T.reshape(16, 16, 16, 16).transpose(0, 2, 1, 3)
    R = R+R.transpose(1, 0, 2, 3)
    R = R+R.transpose(0, 1, 3, 2)
    A = R[a[:, None], b[:, None], a[None, :], b[None, :]]/4
    m = np.where(a == b, 1, 2) if exact else mult
    return A*m[:, None]*m[None, :]


def floats(A):
    return np.asarray(A, dtype=complex)


def search(E, limit=2000):
    U, s, V = svd(floats(E), full_matrices=False)
    keep = s > 1e-8
    inv = (U[:, keep].conj()/s[keep])@V[keep].conj()
    proj = V[keep].T@V[keep].conj()
    W = np.zeros((136, 136), complex)
    last = W
    for k in range(1, limit+1):
        M = lift(W)
        eig, vec = eigh(flip(M))
        R = vec*np.sqrt(np.maximum(0., -eig))
        B = compress(proj@M-flip(R@adj(R)))
        d, v = eigh((B+adj(B))/2)
        if d[0] > .01:
            print('constraint rank estimate', sum(keep), 'iterations', k, flush=True)
            return inv@M, R
        Y = W+.5*(v*np.maximum(0., 1-d))@adj(v)
        W, last = Y+(Y-last)*((k-1)/(k+2)), Y
    raise RuntimeError('search exhausted')


def ball_product(A, B):
    C = acb_mat(A.tolist())*acb_mat(B.tolist())
    return np.array(C.tolist(), dtype=object)


def verify(E, coef, R):
    """Use only ball arithmetic after choosing the multipliers and congruence."""
    T = ball_product(E.T, balls(coef))-flip(ball_product(balls(R), balls(adj(R))))
    H = compress(T, exact=True)
    H = (H+adj(H))/2
    d, v = eigh(floats(H))
    assert min(d) > 0
    Q = balls(v/np.sqrt(d))
    B = ball_product(adj(Q), ball_product(H, Q))
    for row in B-balls(np.eye(len(B))):
        assert sum(abs(x) for x in row) < arb('0.000001')
    print('positive 136 by 136 Hermitian form, row sum error < 1e-6', flush=True)


if __name__ == "__main__":
    ctx.prec = 120
    for case in sys.argv[1:] or ['plain', '1', '0.5', '0.2']:
        print(case, flush=True)
        E = equations(arb(1 if case == 'plain' else case), case != 'plain')
        coef, R = search(E)
        verify(E, coef, R)
