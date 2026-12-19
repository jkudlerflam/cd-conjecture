"""Projected four-site rod, contact energies and unitary hop."""
from dimer import np, k, I, X, Z, H, D, at, head, product

Y = 1j*X@Z
turn = (I+1j*(-X-Y+Z))/2
p = head@np.array([[1], [1j]])/np.sqrt(2)
f = k(I,Z)@p


def check():
    assert np.linalg.norm((k(Y,Z)-np.eye(4))@p) < 1e-14
    assert np.linalg.norm(D@p)+np.linalg.norm(f-D@f) < 1e-14
    assert np.linalg.norm(turn@turn@turn+I) < 1e-14
    assert np.linalg.norm(turn.conj().T@turn-I) < 1e-14
    for a, b in product((0, 1), repeat=2):
        G = (sum(at(D, i, 6) for i in (1, 2, 3))
             +a*at(D, 0, 6)+b*at(D, 4, 6))
        E = k(p if a else np.eye(4), f, p if b else np.eye(4))
        C = E.conj().T@np.linalg.solve(G, E)
        assert np.linalg.norm(C-(3/4, 7/11, 15/26)[a+b]*np.eye(len(C))) < 1e-12
    G = sum(at(D, i, 5) for i in range(4))
    C = k(I, f, p).conj().T@np.linalg.solve(G, k(p, f, I))
    assert np.linalg.norm(C-2*turn/11) < 1e-12
    print("Projected hop and all contacts passed")
    print("11/2 times the inverse block")
    print(C*11/2)


if __name__ == "__main__":
    check()
