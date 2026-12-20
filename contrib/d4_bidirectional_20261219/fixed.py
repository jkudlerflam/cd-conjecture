"""Check a fixed pin and the earlier spectator in ungauged coordinates."""
from handoff import k, np, I, X, H, omega, wall, m, n as mw, D, head, at
from quadratic import cliff, maps, walk, sandwich


def shifts():
    Y = np.array([[0, -1j], [1j, 0]])
    W = k(H, I)@head
    p = k(I[:,0]+1j*I[:,1], I[:,0])
    assert np.linalg.norm(W@W.T@p-wall) < 1e-13
    other = omega*np.array([1, -1])
    assert np.linalg.norm(k(I,X)@wall+W@other) < 1e-13
    assert np.linalg.norm(W.T@k(Y,I)@W) < 1e-13
    inverse = np.linalg.inv(sum(at(D, i, 5) for i in range(4)))
    for j, label in enumerate((omega, other)):
        T = k(I, m, head@label[:,None]).conj().T@inverse@k(head, mw, I)
        U = k(H, mw, head).conj().T@inverse@k(head@label[:,None], m, H)
        assert np.linalg.norm(T-(-1)**j*2*np.sqrt(2)/11*k(I,I[j:j+1])) < 1e-13
        assert np.linalg.norm(U-2j*np.sqrt(2)/11*k(I[:,1-j:2-j],X)) < 1e-13


def scalar(M):
    d = len(M)
    return np.linalg.norm(M-np.eye(d)*M.trace()/d)


def test(n, h, m, fee, pin):
    d = 2**n
    db = 2**(n//2)
    paths = [walk(k0, np.array(h).reshape(2,2), m, 0, fee) for k0 in (n-1,n,n+1)]
    energies, raw, prefix = paths[1]
    W = prefix[:d,:d].T
    W = W/np.linalg.norm(W[:,0])
    a,b,_ = cliff(n)
    pos = np.arange(len(raw))//(2*d)
    # Project the physical spectator into regular groups, keeping the pin flip.
    F = np.zeros_like(raw, dtype=complex)
    for j in range(n-1):
        F += np.kron(np.diag((pos[::d] != j+1).astype(float)), 1j*b[j]@b[j+1])
    Q = np.linalg.eigh(sandwich(raw[:,:d]@W, F))[1][:,:db]
    frame = raw[:,:d]@W@Q
    assert scalar(sandwich(frame, F)) < 1e-10
    rel = energies-energies[0]
    A = raw[:,d:].T@F@frame
    S = A.conj().T@(A/rel[d:,None])
    assert scalar(S) < 1e-10
    flip = np.kron(np.diag((pos[::d] > 0).astype(float)), b[0])
    A = raw.T@flip@frame
    S = A.conj().T@(A/(rel+pin)[:,None])
    assert scalar(S) < 1e-10

    def parts(left, loss):
        e, V, _ = paths[0 if loss else 2]
        J0, F0 = maps(n-int(loss), left)
        if loss:
            # Toggle the bit inserted by J. It is still in physical coordinates.
            f = 1 if left else 1 << (n-1)
            U = J0[np.arange(J0.shape[0])^f,:].T
        else:
            U = F0
        return e-energies[0], V.T@U@frame

    for loss in (False, True):
        e, U = parts(False, loss)
        f, V = parts(True, not loss)
        G = k(U, V)
        costs = (e[:,None]+f+pin).reshape(-1,1)
        assert costs.min() > 0
        T = G.conj().T@(G/costs)
        assert scalar(T) < 1e-10
    print(n, h, m, fee, "pin", pin, "scalar returns passed")


if __name__ == "__main__":
    shifts()
    for n in (2, 4):
        test(n, (-4,2,2,-4), -1, 4, 1)
        test(n, (18,10,-4,16), 7, 6, 3)
