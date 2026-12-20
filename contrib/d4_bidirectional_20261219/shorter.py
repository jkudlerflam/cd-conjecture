"""Test one pin flip and the YY-only spectator in the full path return."""
from handoff import I, X, Y, Z, k, np, wall
from ordinary import check, ctx, sandwich
from fixed import scalar


def pin():
    p = (np.eye(4)-k(X, X))/2
    old = (np.eye(4)+k(Z, Y))/2
    new = np.eye(4)/2+k(np.diag([1, 0]), Y)
    assert np.count_nonzero(np.triu(new, 1)) == 1
    assert np.linalg.norm(p@(old-new)@p) == 0
    assert np.linalg.norm(p@new@wall) < 1e-14
    assert np.linalg.norm(p@k(Y, I)@p) == 0


def one_sided(n, energies, raw, W, b):
    d = 2**n
    db = 2**(n//2)
    ground = raw[:, :d]@W
    F = np.zeros_like(raw, dtype=complex)
    predicted = np.zeros((d, d), complex)
    for i in range(1, n):
        mask = np.repeat(np.arange(n+1) < i, 2)
        # The first physical bit is the least significant in walk().
        op = -k(np.eye(2**(n-i-1)), Y, X, np.eye(2**(i-1)))
        assert np.linalg.norm(op-1j*b[i-1]@b[i]) < 1e-13
        F += k(np.diag(mask), op)
        coef = np.linalg.norm(ground[:2*i*d])**2/d
        assert 0 < coef < 1
        predicted += coef*op
    C = sandwich(ground, F)
    assert np.linalg.norm(C-predicted) < 1e-11
    w, V = np.linalg.eigh(C)
    Q = V[:, :db]
    assert w[db]-w[0] > 1e-7 and w[db-1]-w[0] < 1e-11
    T = raw[:, d:].T@F@ground@Q
    assert scalar(T.conj().T@(T/(energies[d:]-energies[0])[:, None])) < 1e-10
    return Q


if __name__ == "__main__":
    pin()
    ctx.prec = 560
    for n in (2, 4):
        for h, m, F, fee in (((-4, 2, 2, -4), -1, 0, 4), ((18, 10, -4, 16), 7, 0, 6)):
            check(n, h, m, F, fee, 0, 0, side=(1, 0), spectator=one_sided)
            check(n, h, m, F, fee, -2, 2, side=(3, -1), spectator=one_sided)
