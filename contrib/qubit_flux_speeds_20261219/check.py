"""Independent checks on generated examples and the quartic construction."""
import numpy as np
from speed import fits, N, SCALE, sturm, det, repeated

rng = np.random.default_rng(80341)


def approx(A):
    return np.rint(A*SCALE).astype(int).tolist()


def examples():
    for it in range(80):
        V = rng.uniform(.05, .4, size=8)
        F, G = rng.normal(size=(2, 2, 8))
        A, B = F@F.T, G@G.T
        U, W = (F*V)@F.T, (G*V)@G.T
        M = (F*V**2)@G.T
        dummy = np.zeros((2, 2))
        data = list(map(approx, [A, U, dummy, dummy, B, W, dummy, dummy, M, dummy]))
        a, b = 0.04, 0.41
        assert fits(data, round(a*N), round(b*N))
        # Decompose each column over the two endpoints and contract the cross block.
        q = V**2 / ((a+b)*V-a*b)
        X, Y = ((F*((b-V)*q))@G.T, (F*((V-a)*q))@G.T)
        np.testing.assert_allclose(a*a*X+b*b*Y, (b-a)*M)
        for D, E, T in ((b*A-U, b*B-W, X), (U-a*A, W-a*B, Y)):
            assert min(np.linalg.eigvalsh(np.block([[D, T], [T.T, E]]))) > 0
        if it < 10:
            data[8] = approx(1000*M)
            assert not fits(data, round(a*N), round(b*N))
    print("80 generated speed models and ten oversized cross blocks checked")


def identity():
    for n in range(2, 8):
        for _ in range(20):
            X, A, B = rng.normal(size=(3, n, n))
            A, B = A.T@A+np.eye(n), B.T@B+np.eye(n)
            U, s, V = np.linalg.svd(X)
            Q = U@V
            T, _, R = np.linalg.svd(A@X@B)
            P = T@R
            L = np.linalg.solve(B, P.T@A@Q)
            H = (V.T*np.sqrt(s))@V
            D = np.linalg.solve(H, L@H)
            np.testing.assert_allclose(D, D.T, rtol=1e-7, atol=1e-8)
            Y = H@np.linalg.eigh((D+D.T)/2)[1]
            np.testing.assert_allclose(X, Q@Y@Y.T, atol=1e-9)
            for J, K in [(np.eye(n), np.eye(n)), (A, B)]:
                rankone = np.linalg.norm(J@Q@Y, axis=0) * np.linalg.norm(K@Y, axis=0)
                np.testing.assert_allclose(sum(rankone), np.linalg.svd(J@X@K, compute_uv=False).sum())
    print("120 simultaneous nuclear norm decompositions checked")


if __name__ == "__main__":
    assert sturm([6, -5, 1]) == 2 and sturm([1, -2, 1]) == 1
    assert repeated([1, -2, 1]) and not repeated([6, -5, 1])
    for _ in range(80):
        A, B = rng.integers(-10, 11, (2, 4, 4))
        P = det([[(int(a), int(b)) for a, b in zip(row, col)] for row, col in zip(A, B)])
        z = np.arange(6)
        f = np.array([np.linalg.det(A+t*B) for t in z])
        g = np.polynomial.polynomial.polyval(z, P)
        np.testing.assert_allclose(f, g*(f@g)/(g@g), rtol=1e-8, atol=1e-5)
    print("root counts and 80 quartic determinants checked")
    examples()
    identity()
