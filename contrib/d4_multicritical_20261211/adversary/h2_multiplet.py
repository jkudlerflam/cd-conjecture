"""H2 attack: a band that is one eigenvalue branch of an n-fold degenerate multiplet split at FIRST order by a
nearest-neighbour (one-site) hop has nu = 1 yet more than 2 Fermi points; the locality bound |a_j| <= C (K eps)^j
fails for it although each application of V moves the object by one site."""
import numpy as np
rng = np.random.default_rng(5)
ks = np.linspace(-np.pi, np.pi, 4000, endpoint=False)
def count(E):
    best = 0
    for mu in np.linspace(E.min(), E.max(), 2000)[1:-1]:
        s = np.sign(E - mu); best = max(best, int((s != np.roll(s, 1)).sum()))
    return best
best = (0, None)
for n in (2, 3):
    for t in range(400):
        A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); A = A + A.conj().T
        B = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        E = np.array([np.linalg.eigvalsh(A + B * np.exp(1j * k) + B.conj().T * np.exp(-1j * k)) for k in ks])
        for b in range(n):
            c = count(E[:, b])
            if c > best[0]: best = (c, (n, b))
    print("n =", n, "max Fermi points of a single band (first-order, NN hop):", best)
    # eps-scaling: H = E0*1 + eps*(A + B z + h.c.): Fourier coefficients of a band are linear in eps (nu = 1) at all j
