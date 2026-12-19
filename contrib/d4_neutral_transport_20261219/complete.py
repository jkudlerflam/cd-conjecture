"""All spectator correction columns, exact reduction against arbitrary group-changing paths."""
import numpy as np

from virtual import I, frame, kron, norm, rand, sigma2, spectator_split, rng


def setup(q, o, F, G, w, a, b):
    # Include arbitrary allowed-head to wrong-head tilt and a wall to wrong-head swap.
    X, Y = np.eye(4)[:, :2], np.eye(4)[:, 2:]
    XX, YY, XY, YX = [kron(c, d) for c, d in ((X, X), (Y, Y), (X, Y), (Y, X))]
    z = YX@o.reshape(4, 1)
    wrong = XY@q.reshape(4, 1)
    t = w+q*rand(1)
    W = z@(F.reshape(1, 4)@YY.T)+(XX@G.reshape(4, 1))@z.T.conj()
    W += z@(XY@t.reshape(4, 1)).T.conj()
    W += (XX@a.reshape(4, 1)+YY@b.reshape(4, 1)+XY@rand(4, 1))@wrong.T.conj()
    U, H = YX@YX.T-z@z.T.conj(), wrong@wrong.T.conj()
    return U, H, W+W.conj().T


def apply(h, v):
    out = np.zeros_like(v, dtype=complex)
    for j in range(4):
        out += (h@v.reshape(4**j, 16, 4**(3-j)*v.shape[1])).reshape(v.shape)
    return out


def literal(E, q, o, F, G, w, a, b):
    U, H, W = setup(q, o, F, G, w, a, b)
    X, Y = np.eye(4)[:, :2], np.eye(4)[:, 2:]
    head = kron(X, Y)@E.reshape(4, 3)
    src = kron(X, head, Y, Y)
    tgt = kron(X, X, head, Y)
    V = np.column_stack((src, tgt))
    assert norm(apply(U+H, V)) < 1.e-10
    R = apply(W, V)
    # Work on all masks with fixed exterior letters. No second-order path can
    # change an exterior group and restore it while toggling the middle site.
    out = 0
    for i in range(8):
        groups = [X]+[Y if i & (1 << j) else X for j in range(3)]+[Y]
        basis = kron(*groups)
        bare = basis.T@R
        if min(norm(bare[:, :24]), norm(bare[:, 24:])) < 1.e-12:
            continue
        e, u = np.linalg.eigh(basis.T@apply(U, basis))
        p = basis@u[:, e < 1.e-9]
        e, u = np.linalg.eigh(p.T.conj()@apply(H, p))
        v = u.T.conj()@(p.T.conj()@R)
        # A nonzero overlap with the common kernel would be a first-order term.
        assert norm(v[e < 1.e-9]) < 1.e-8
        v = v[e > 1.e-9]/np.sqrt(e[e > 1.e-9, None])
        out -= v[:, 24:].T.conj()@v[:, :24]
    return out


def formula(E, q, o, F, G, w, a, b):
    d, h = q.conj()@o, o@q.conj()
    A, B = d.conj()@d.T, h.conj().T@h
    U, S = np.linalg.eigh(A)[1], np.linalg.eigh(B)[1]
    A, B = U.T.conj()@A@U, S.T.conj()@B@S
    J = np.diag(1./np.diag(kron(A, I)+kron(I, B)))
    d, h = U.T@d, (h@S).conj()
    a, b = U.T.conj()@a, b@S.conj()
    # Storage in spectator eigenbases. Slots 1,2,3 retain the physical basis.
    out = np.zeros((2, 2, 3, 2, 2, 3, 2, 2), complex)
    for s, c in enumerate(E.transpose(2, 0, 1)):
        for t, z in enumerate(E.transpose(2, 0, 1)):
            l, r = np.zeros((4, 4), complex), np.zeros((4, 4), complex)
            for i in range(2):
                for j in range(2):
                    m = np.outer(a[i], d[j])+(i == j)*G
                    block = (S*np.diag(J)[2*j:2*j+2])@S.T.conj()
                    l[2*i:2*i+2, 2*j:2*j+2] = m@z.conj()@block
                    n = np.outer(h[:, i], b[:, j].conj())+(i == j)*F
                    block = (U*np.diag(J)[i::2])@U.T.conj()
                    r[i::2, j::2] = block@c@n
            tmp = np.vdot(w, c)*kron(l, I)+np.vdot(z, w)*kron(I, r)
            out[:, :, t, :, :, s, :, :] = -tmp.reshape([2]*6)
    return kron(U, np.eye(6), S)@out.reshape(24, 24)@kron(U, np.eye(6), S).T.conj()


def test(ratio, direct):
    q, o = frame(ratio), frame(ratio)
    E = np.linalg.qr(np.column_stack((q.ravel(), rand(4, 3))))[0][:, 1:]
    E = E.reshape(2, 2, 3)
    F, w, a, b = (rand(2, 2) for _ in range(4))
    G = -np.linalg.solve(o.conj(), F@o)
    args = (E, q, o, F, G, w)
    d = formula(*args, a, b)
    m, err = spectator_split(d)
    if direct:
        actual = literal(*args, a, b)
        z, delta = spectator_split(actual-d)
        assert delta < 1.e-7*norm(d)
        from neutral import norm as residual
        assert residual(E, z) < 1.e-7*norm(d)
    assert sigma2(E, m) < 500*err+1.e-8
    return sigma2(E, m)/err


if __name__ == '__main__':
    for ratio in (1., .6, .2, .04):
        ratios = [test(ratio, j < 3) for j in range(50)]
        print('ratio', ratio, 'largest missing direction 2 / leakage', round(max(ratios), 6))
    print('200 tests including 12 all-mask checks')
