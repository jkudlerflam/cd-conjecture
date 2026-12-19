"""Direct checks of the two boundary blocks and their condition numbers."""
from flips import I, J, adj, draw, kron, norm, np, rng


def test(case):
    t = rng.uniform(.01, .91)
    d = np.exp(rng.uniform(-3, 3))
    z = t*np.exp(2j*np.pi*rng.random())
    X = I[::-1]
    N = kron(I, X)@J
    P = J@adj(J)
    Q = (np.eye(4)+kron(X, X))/2
    h = np.array([[1, z], [z.conjugate(), 1]])
    D = J@h@adj(J)
    A, B = P@draw(4, 4), Q@draw(4, 4)
    T = draw(2, 2)
    if case == 1:
        T[0] = 0
    elif case == 2:
        T[0] = (1+1j)*T[1]
    elif case == 3:
        T[:] = 0
    G = kron(D, I)+d*kron(I, Q)
    V = kron(A, I)+kron(I, B)+kron(I, kron(T, I))
    Z = np.linalg.solve(G, V)
    exterior = kron(G, I)+kron(np.eye(4), D)
    full = kron(V, I)
    loss = kron(adj(V)@Z, I)-adj(full)@np.linalg.solve(exterior, full)
    a, b = 1/(1-t*t), -z/(1-t*t)
    inv = np.linalg.inv(h)
    def blocks(q):
        H = inv+(a+q)*I
        R = np.linalg.inv(H@H-abs(b)**2*I)
        return R, H@R
    R, C = blocks(0)
    L, E = blocks(2/d)
    assert norm(inv@R@inv-(2*I-h)/4) < 1e-11
    assert np.linalg.cond(np.linalg.solve(E, L)) < (1+t)/(1-t)

    U = -inv@adj(J)@kron(I, X@T)
    S = []
    for s in (0, 1):
        Zs = Z[1-s::2, s::2]
        assert norm(adj(J)@Zs-U) < 1e-10
        S.append(adj(N)@Zs)
    H = adj(U)@R@U
    K = adj(U)@C@U
    for s in (0, 1):
        for r in (0, 1):
            if s == r:
                target = K+adj(S[s])@E@S[s]
            else:
                target = -(b if s else b.conjugate())*(H+adj(S[s])@L@S[r])
            actual = loss[1+s::4, 1+r::4]
            assert norm(target-actual) < 1e-9*(1+norm(target))

    if case in (0, 2):
        subspace = adj(adj(J)@kron(I, X@T))
        subspace /= np.linalg.norm(subspace, axis=0)
        M = adj(subspace)@H@subspace
        C0 = adj(subspace)@K@subspace
        assert np.linalg.cond(M)+1e-10 >= (1+t)/(1-t)
        eig, frame = np.linalg.eigh(C0)
        def half():
            gamma = eig[-1]*(1+np.exp(rng.uniform(-4, 4)))
            return (frame/np.sqrt(gamma-eig))@adj(frame)
        assert np.linalg.cond(half()@M@half())+1e-9 >= np.linalg.cond(M)


if __name__ == "__main__":
    for case in range(4):
        for trial in range(100):
            test(case)
    print("400 four-site checks including rank-deficient and zero site maps passed")
