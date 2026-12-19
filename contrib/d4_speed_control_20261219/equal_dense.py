"""Direct high inverse, three-cell negative returns and fast vacuum comparison."""
from flint import fmpq as Q
import numpy as np

from equal_source import channel
from two_rates_dense import I, X, Y, Z, K, P, beta1, beta2, path, centered, ring
from beta_dense import V, place, both, cost, bad, heads


def lifted(k, col):
    """Extract the two-path matrix from the full six-site high inverse."""
    rot = np.diag(np.exp(1j*np.pi*np.array([-1, 1])/8))
    U, W = K(rot, I), K(I, rot)
    A = U@bad@U.conj().T
    B = W@cost@W.conj().T*(2*float(k))
    D = place(1, B)+place(2, A)+place(3, B)
    p = U@V@np.array([[1-1j], [1+1j]])/2
    q = U@V@np.ones((2, 1))
    head = U@heads
    h = np.eye(24)
    N, M = K(np.diag([0, 0, 1]), np.eye(8)), K(np.diag([1, 0, 0]), np.eye(8))
    response = np.zeros((24**2,)*2, complex)
    for l, r in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        def inj(mid):
            return both(head if l else np.eye(4), mid, head if r else np.eye(4))
        src = inj(p)
        dest = inj(q) if col else src
        raw = dest.conj().T@np.linalg.solve(D+l*place(0, A)+r*place(4, A), src)
        left = [(I, N), (X, K(np.diag([0, 0, 1]), K(X, P)))] if l else [(np.eye(4), h-N)]
        right = [(I, M), (Y, K(np.diag([1, 0, 0]), K(Y, np.eye(4))))] if r else [(np.eye(4), h-M)]
        terms = [(K(a, b), K(c, d)) for a, c in left for b, d in right]
        if not (l or r):
            L = K(np.diag([1, 1, 0]), K(I, 1j*P@beta2))
            R = K(np.diag([0, 1, 1]), K(-Z, beta1))
            terms.append((both(I, X, Y, I), K(L, R)))
        check = raw.copy()
        for physical, tape in terms:
            coef = np.vdot(physical, raw).real/len(raw)
            check -= coef*physical
            response += coef*tape
        assert np.linalg.norm(check) < 1e-12
    return response


def run():
    E, T, W = path()
    T[:, :4] = W
    E[:4] = 0
    assert np.linalg.norm(T.T@T-np.eye(24)) < 1e-11
    G, bonds = ring(3)
    link = bonds(K(1j*beta2@P, beta1))
    corr = -np.trace(G.conj().T@link@G).real/len(G.T)/3
    print("finite-ring -<link>", "%.10g" % corr)
    pair = K(T, T).T
    inject = K(W, W)
    def reduced(response, second):
        A = pair@(response@inject)
        if second:
            denom = (1+E[:, None]+E[None, :]).reshape(-1, 1)
            # A wall excitation has to be removed on the same bond.
            B = bonds(-A.conj().T@(A/denom))
        else:
            # Sum all three insertions before returning, including internal F.
            total = np.zeros((24**3, 4**3), complex)
            one = K(A, np.eye(24)[:, :4]).reshape((24,)*3+(4,)*3)
            for i in range(3):
                s = [(j-i) % 3 for j in range(3)]
                total += one.transpose(s+[j+3 for j in s]).reshape(total.shape)
            denom = (E[:, None, None]+E[None, :, None]+E[None, None, :]).reshape(-1, 1)
            denom[denom == 0] = np.inf
            B = -total.conj().T@(total/denom)
        return centered(G.conj().T@B@G)

    base = lifted(Q(1, 4), 0)
    unit = [reduced(base, j)/float(channel(Q(1, 4), 0)[0]) for j in (0, 1)]
    weights = [np.linalg.norm(W[8*j:8*j+8, 0])**2 for j in range(3)]
    F = both(np.diag([1, 0, 1]), I, 1j*beta1@beta2, np.eye(24))
    for k in [Q(1, 10), Q(1, 7), Q(1, 5)]:
        for j in (0, 1):
            d, b, z, _ = [float(x) for x in channel(k, j)]
            O = -lifted(k, j)
            if not j:
                e = -z/np.sqrt(2)*(1-weights[0])*(1-weights[2])/(1-weights[1])
                assert e > 0
                O += e*F
                B = bonds(inject.T@O@inject)
                assert np.linalg.norm(centered(G.conj().T@B@G)) < 1e-12
                assert np.linalg.norm(B@G-G@(G.conj().T@B@G)) < 1e-12
            response = reduced(O, j)
            pred = (d-corr*b/np.sqrt(2))*unit[j]
            assert np.linalg.norm(response-pred) < 2e-12
            assert np.linalg.norm(response-d*unit[j]) > 1.e-10
            print(k, "column", j, "error < 2e-12, signal %.4g" % np.linalg.norm(pred))


if __name__ == "__main__":
    run()
