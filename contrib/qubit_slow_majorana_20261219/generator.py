"""Finite algebra checks for (94), (99) and the derivative splitting of (100)."""
import numpy as np


def check():
    rng = np.random.default_rng(12734)
    n = 10
    x = []
    w = np.eye(1)
    for j in range(n//2):
        for a in (np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]])):
            x.append(np.kron(np.kron(w, a), np.eye(2**(n//2-j-1))))
        w = np.kron(w, np.diag([1, -1]))
    x = np.array(x)
    bond = 1j*x @ np.roll(x, -1, axis=0)
    kernel = rng.normal(size=n)
    kernel += kernel[(-np.arange(n)) % n]
    avg = np.array([sum(np.roll(kernel, j)[:, None, None]*bond) for j in range(n)])
    interaction = -sum(bond @ avg)

    def anti(a, b):
        return a@b + b@a

    def comm(a, b):
        return a@b - b@a

    def close(a, b):
        assert np.max(np.abs(a-b)) < 1e-11

    word = np.eye(len(w))
    for _ in range(8):
        f = (rng.normal(size=n)+1j*rng.normal(size=n))/np.sqrt(2*n)
        packet = sum(f[:, None, None]*x)
        split = -2j*sum(
            (f[(j+1) % n]+f[j-1])*anti(x[j], avg[j])
            - f[j-1]*anti(x[j], avg[j]+avg[j-1]) for j in range(n))
        close(comm(interaction, packet), split)
        word = word@packet
        close(comm(interaction, word), -sum(anti(comm(bond, word), avg)))
    print("8 complex packets and overlapping words agree to 1e-11")

    # Take the graded derivative of each cubic explicitly before contracting.
    for sign in (-1, 1):
        def pair(a, b):
            return 2j*sign/(np.pi*(b-a)) if (b-a) % 2 else 0.

        for l in range(2, 101):
            means = np.zeros(2, dtype=complex)
            for s, offsets in ((1, [0, -l, 1-l]), (-1, [0, l-1, l])):
                for k, a in enumerate(offsets):
                    means[a % 2] += 2j*s*(-1)**k*pair(*(offsets[:k]+offsets[k+1:]))
            close(means, 0)
    print("both offset parity means vanish for both signs through distance 100")


if __name__ == "__main__":
    check()
