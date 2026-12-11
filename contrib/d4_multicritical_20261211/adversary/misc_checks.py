"""Adversary misc checks (own code): F1 (p=1 one-particle Fermi count <= 6), S2 (PF: stoquastic U(1) bond ->
every charge sector's ring ground state at K=0), W2 zigzag decoupling (two dimerized d=2 wires in one d=4 NN bond),
W6 (tj3 bond vs -Pi_graded)."""
import numpy as np
rng = np.random.default_rng(11)
def fermi_count(H_of_k, nk=4001):
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    E = np.array([np.linalg.eigvalsh(H_of_k(k)) for k in ks])   # sorted bands
    best = 0
    for mu in np.linspace(E.min(), E.max(), 600):
        s = np.sign(E - mu); best = max(best, int((s != np.roll(s, 1, axis=0)).sum()))
    return best
def f1():
    mx = 0
    for trial in range(200):
        h = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); h = h + h.conj().T
        V1 = [4 * a for a in (1, 2, 3)] + [a for a in (1, 2, 3)]      # |a0>, |0a>
        Pm = np.zeros((16, 16)); Pm[np.ix_(V1, V1)] = 1
        h = h * Pm                                            # keep V1 block only (+ zero elsewhere): sector invariant
        A0 = h[np.ix_(V1[:3], V1[:3])]; A1 = h[np.ix_(V1[3:], V1[3:])]; Q = h[np.ix_(V1[3:], V1[:3])]
        # particle at j: bond (j,j+1) sees |a0>, bond (j-1,j) sees |0a>; hop j->j+1 amplitude <0a'|h|a0>
        Hk = lambda k: A0 + A1 + Q * np.exp(-1j * k) + Q.conj().T * np.exp(1j * k)
        mx = max(mx, fermi_count(Hk, 1001))
    return mx
def s2():
    from itertools import product
    L = 6; d = 4
    # random stoquastic U(1) (q=0..3) bond: off-diagonal <= 0, charge conserving
    h = np.zeros((16, 16))
    for a, b, c, e in product(range(4), repeat=4):
        if a + b == c + e and (a, b) != (c, e) and 4 * a + b < 4 * c + e:
            v = -abs(rng.normal()); h[4*a+b, 4*c+e] = h[4*c+e, 4*a+b] = v
    for a, b in product(range(4), repeat=2): h[4*a+b, 4*a+b] = rng.normal() * 2
    states = np.array(list(product(range(4), repeat=L)))
    idx = {tuple(s): i for i, s in enumerate(states)}
    H = np.zeros((4**L, 4**L))
    for i, s in enumerate(states):
        for j in range(L):
            k = (j + 1) % L; pin = 4*s[j] + s[k]
            for po in np.nonzero(h[:, pin])[0]:
                t = s.copy(); t[j], t[k] = divmod(po, 4); H[idx[tuple(t)], i] += h[po, pin]
    T = np.zeros((4**L, 4**L))
    for i, s in enumerate(states): T[idx[tuple(np.roll(s, 1))], i] = 1
    Ks = []
    for n in range(1, 3 * L):
        sel = np.nonzero(states.sum(1) == n)[0]
        w, v = np.linalg.eigh(H[np.ix_(sel, sel)])
        g = v[:, np.abs(w - w[0]) < 1e-9]
        Tn = T[np.ix_(sel, sel)]
        ev = np.linalg.eigvals(g.T @ Tn @ g)
        Ks.append(np.round(np.angle(ev) / (2*np.pi/L), 6).tolist())
    return Ks
def zigzag():
    # site = A(x)B; bond h1(A_j,B_{j+1}) + h2(B_j,A_{j+1}); ring of L sites -> wires
    X = np.array([[0, 1], [1, 0.]]); Z = np.diag([1., -1]); I = np.eye(2)
    h1 = np.kron(X, X) + 0.3 * np.kron(Z, Z); h2 = np.kron(X, X) + 1.7 * np.kron(Z, I)   # different bonds
    # 4-qubit order (A_j, B_j, A_j+1, B_j+1)
    def op(o2, q1, q2):
        # embed two-qubit operator on qubits q1,q2 of 4
        out = np.zeros((16, 16))
        for i in range(16):
            bits = [(i >> (3 - t)) & 1 for t in range(4)]
            for o in range(4):
                amp = o2[o, 2*bits[q1] + bits[q2]]
                if amp:
                    nb = bits.copy(); nb[q1], nb[q2] = divmod(o, 2)
                    out[sum(b << (3 - t) for t, b in enumerate(nb)), i] += amp
        return out
    hb = op(h1, 0, 3) + op(h2, 1, 2)
    # ring L=4 sites -> spectrum vs two dimerized 4-qubit wires (A0 B1 A2 B3 ...) each with bonds h1,h2 alternating
    L = 4
    def chain(bonds, n, ring_pairs):
        H = np.zeros((2**n, 2**n))
        for (q1, q2, o2) in ring_pairs:
            for i in range(2**n):
                bits = [(i >> (n-1-t)) & 1 for t in range(n)]
                for o in range(4):
                    amp = o2[o, 2*bits[q1] + bits[q2]]
                    if amp:
                        nb = bits.copy(); nb[q1], nb[q2] = divmod(o, 2)
                        H[sum(b << (n-1-t) for t, b in enumerate(nb)), i] += amp
        return H
    # full: qubits 2j = A_j, 2j+1 = B_j
    pairs = []
    for j in range(L):
        k = (j + 1) % L
        pairs += [(2*j, 2*k+1, h1), (2*j+1, 2*k, h2)]
    Hf = chain(None, 2*L, pairs)
    # wire: A0-B1-A2-B3-(A0): bonds h1(A0,B1), h2(B1,A2), h1(A2,B3), h2(B3,A0)
    Hw = chain(None, 4, [(0, 1, h1), (1, 2, h2), (2, 3, h1), (3, 0, h2)])
    ew = np.linalg.eigvalsh(Hw); ef = np.linalg.eigvalsh(Hf)
    two = np.sort(np.add.outer(ew, ew).ravel())
    return np.abs(two - ef).max()
def tj3():
    # -Pi_graded on {0 boson, 1,2,3 fermions} vs README bond (t=J=1,V=0)
    par = [0, 1, 1, 1]
    Pg = np.zeros((16, 16)); hr = np.zeros((16, 16))
    for a in range(4):
        for b in range(4):
            Pg[4*b+a, 4*a+b] = (-1) ** (par[a]*par[b])
    for a in (1, 2, 3):
        hr[4*a, a] -= 1; hr[a, 4*a] -= 1
        for b in (1, 2, 3):
            hr[4*b+a, 4*a+b] += 1
    D = hr - (-Pg)
    return {k: D[k] for k in zip(*np.nonzero(D))}
if __name__ == "__main__":
    print("W6: (README bond) - (-Pi_graded) nonzero entries:", tj3())
    print("W2 zigzag: max |spec(full L=4 ring) - spec(wire)+spec(wire)| =", zigzag())
    print("F1 p=1: max Fermi points over 200 random sector-preserving bonds:", f1(), "(bound 6)")
    print("S2: ground-state momenta (units 2pi/L) per charge sector, random stoquastic bond, L=6:", s2())
