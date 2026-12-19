"""Check the boundary rank bound for independent same-group source maps."""
import numpy as np

rng = np.random.default_rng(743150)
kron = np.kron
I = np.eye(2)
J = np.eye(4)[:, [0, 3]]


def adj(M):
    return M.conj().T


def norm(M):
    return np.linalg.norm(M, 2)


def draw(n, m):
    return rng.normal(size=(n, m))+1j*rng.normal(size=(n, m))


def transverse():
    a = rng.uniform(-np.pi, np.pi)
    return np.array([[0, np.exp(-1j*a)], [np.exp(1j*a), 0]])


def test(gauge):
    P = J@J.T
    Q = (np.eye(4)+kron(transverse(), transverse()))/2
    L = draw(2, 2)
    X, Y = draw(4, 4), draw(4, 4)
    D, H = P@(adj(X)@X+np.eye(4))@P, Q@(adj(Y)@Y+np.eye(4))@Q
    upper = max(norm(D), norm(H))
    A, B = (D@kron(I, L), H@kron(L, I)) if gauge else (P@draw(4, 4), Q@draw(4, 4))
    V = kron(A, I)+kron(I, B)
    G = kron(D, I)+kron(I, H)
    U = np.linalg.solve(G, V)
    right = np.linalg.pinv(H)@B
    assert norm(kron(P, I)@U-kron(np.linalg.pinv(D)@A, I)) < 1e-11
    bulk = kron(adj(A)@np.linalg.pinv(D)@A, I)+kron(I, adj(B)@right)
    assert norm(bulk-adj(V)@U) < 1e-10
    F = kron(G, I)+kron(np.eye(4), D)
    loss = kron(bulk, I)-adj(kron(V, I))@np.linalg.solve(F, kron(V, I))
    delta, rows = [], []
    sigma = 1-1/np.sqrt(2.)
    for c in (0, 1):
        other = 1-c
        basis = kron(np.eye(4), I[:, c:c+1])
        flip = kron(np.eye(4), I[:, other:other+1]).T@U@basis
        delta.append(norm(flip))
        assert norm(P@flip) < 1e-11
        rows.append(2*kron(I, I[:, c:c+1]).T@right@kron(I, I[:, c:c+1]))
        indices = [4*j+2*c+other for j in range(4)]
        M = loss[np.ix_(indices, indices)]
        a, b, _, d = np.linalg.eigvalsh(M)
        assert max(abs(a), abs(b)) < 1e-10
        assert d+1e-10 >= sigma/(1+sigma)*norm(flip)**2
    R = sum(rows)/2
    dist = max(norm(A-D@kron(I, R)), norm(B-H@kron(R, I)))
    assert dist <= upper*(2+np.sqrt(2))*max(delta)+1e-10
    if gauge:
        allowed = kron(np.eye(4), np.eye(4)-P)
        assert norm(U-kron(kron(I, L), I)) < 1e-10
        assert norm(allowed@loss@allowed) < 1e-10
    else:
        assert dist > 1e-3


if __name__ == '__main__':
    for pure in (False, True):
        for _ in range(200):
            test(pure)
        print(200, "local inversions, pure one-site form", pure, "passed")
