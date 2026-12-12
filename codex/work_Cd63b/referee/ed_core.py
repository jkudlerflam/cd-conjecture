"""Referee ED core (independent of the Cd63b scripts).

Bond h = Jp (SxSx+SySy) + D (SxSy - SySx) + Jz SzSz - (B/2)(Sz x 1 + 1 x Sz),
spin-1/2 operators, ring of N sites, bonds (x, x+1 mod N); at N = 2 both
oriented bonds (0,1) and (1,0) are included.

Sector code: bit = 1 means a down spin.  The coefficient of S_x^+ S_y^- in the
bond on (x,y) is (Jp + i D)/2; that operator moves a down spin from x to y.
This is cross-checked against a brute-force Kronecker build in selftest().
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from itertools import combinations
from scipy.optimize import minimize

sx = np.array([[0, 1], [1, 0]], complex) / 2
sy = np.array([[0, -1j], [1j, 0]]) / 2
sz = np.array([[1, 0], [0, -1]], complex) / 2
I2 = np.eye(2)


def bond_matrix(Jp, D, Jz, B):
    return (Jp * (np.kron(sx, sx) + np.kron(sy, sy))
            + D * (np.kron(sx, sy) - np.kron(sy, sx))
            + Jz * np.kron(sz, sz)
            - 0.5 * B * (np.kron(sz, I2) + np.kron(I2, sz)))


def full_ring_H(h4, N):
    """Brute force 2^N Hamiltonian from a 4x4 bond (basis |s1 s2>, s=0 up)."""
    dim = 2 ** N
    H = np.zeros((dim, dim), complex)
    h4 = h4.reshape(2, 2, 2, 2)
    for x in range(N):
        y = (x + 1) % N
        bonds = [(x, y)]
        if N == 2 and x == 1:
            bonds = [(1, 0)]
        for (a, b) in bonds:
            for s in range(dim):
                bits = [(s >> (N - 1 - k)) & 1 for k in range(N)]
                for na in range(2):
                    for nb in range(2):
                        amp = h4[na, nb, bits[a], bits[b]]
                        if amp == 0:
                            continue
                        nbits = list(bits)
                        nbits[a] = na
                        nbits[b] = nb
                        t = 0
                        for k in range(N):
                            t = (t << 1) | nbits[k]
                        H[t, s] += amp
    return H


_cache = {}


def sector_basis(N, m):
    key = (N, m)
    if key in _cache:
        return _cache[key]
    states = np.array([sum(1 << k for k in c) for c in combinations(range(N), m)], dtype=np.int64)
    states.sort()
    lookup = -np.ones(1 << N, dtype=np.int64)
    lookup[states] = np.arange(len(states))
    # precompute hopping lists per bond
    hops = []
    bondlist = [(x, (x + 1) % N) for x in range(N)]
    if N == 2:
        bondlist = [(0, 1), (1, 0)]
    diag_count = np.zeros(len(states))  # number of antiparallel bonds
    for (x, y) in bondlist:
        bx = (states >> x) & 1
        by = (states >> y) & 1
        diag_count += (bx != by)
        sel = (bx == 1) & (by == 0)  # down spin at x, up at y: move x->y
        src = np.nonzero(sel)[0]
        tgt = lookup[states[sel] ^ ((1 << x) | (1 << y))]
        hops.append((src, tgt))
    _cache[key] = (states, hops, diag_count)
    return _cache[key]


def sector_H(N, m, t, Jz):
    """Zero-field sector Hamiltonian. t = (Jp + i D)/2 is the forward hop x->x+1."""
    states, hops, nanti = sector_basis(N, m)
    dim = len(states)
    nb = 2 if N == 2 else N
    diag = Jz / 4 * (nb - 2 * nanti)
    rows = [np.arange(dim)]
    cols = [np.arange(dim)]
    vals = [diag.astype(complex)]
    for (src, tgt) in hops:
        rows += [tgt, src]
        cols += [src, tgt]
        vals += [np.full(len(src), t, complex), np.full(len(src), np.conj(t), complex)]
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim))


def lowest(Hs):
    dim = Hs.shape[0]
    if dim <= 600:
        return np.linalg.eigvalsh(Hs.toarray())[0]
    # random start vector: a uniform start is translation invariant and would
    # confine Lanczos to zero momentum, missing twisted ground states
    rng = np.random.default_rng(dim)
    v0 = rng.normal(size=dim) + 1j * rng.normal(size=dim)
    try:
        e = spla.eigsh(Hs, k=1, which='SA', v0=v0, ncv=40, tol=1e-12, maxiter=50000)[0]
    except spla.ArpackNoConvergence as err:
        e = err.eigenvalues
        if len(e) == 0:
            X = rng.normal(size=(dim, 4)) + 1j * rng.normal(size=(dim, 4))
            e = spla.lobpcg(Hs, X, largest=False, tol=1e-10, maxiter=5000)[0]
    return np.min(e)


def sector_energies(N, Jp, D, Jz):
    """G[m] = lowest zero-field energy with m down spins, m = 0..N."""
    t = (Jp + 1j * D) / 2
    G = np.zeros(N + 1)
    for m in range(0, N // 2 + 1):
        G[m] = lowest(sector_H(N, m, t, Jz))
    for m in range(N // 2 + 1, N + 1):
        G[m] = G[N - m]   # spin reversal + complex conjugation
    return G


def half_range_M(Jp, D, Jz, B):
    J = np.hypot(Jp, D)
    vals = [Jz / 4 + B / 2, Jz / 4 - B / 2, -Jz / 4 + J / 2, -Jz / 4 - J / 2]
    return (max(vals) - min(vals)) / 2


def M_opt(h4, starts=6, rng=None):
    """Gauge-optimized half spread: min over Hermitian o of spread(h + o x 1 - 1 x o)/2.
    (alpha cancels; the trace part of o cancels.)  Convex, nonsmooth: Nelder-Mead
    from several starts, then polish."""
    rng = np.random.default_rng(0) if rng is None else rng
    paulis = [sx * 2, sy * 2, sz * 2]

    def f(p):
        o = sum(pi * P for pi, P in zip(p, paulis))
        hp = h4 + np.kron(o, I2) - np.kron(I2, o)
        e = np.linalg.eigvalsh(hp)
        return (e[-1] - e[0]) / 2

    best = f(np.zeros(3))
    scale = np.abs(h4).max() + 1e-12
    for k in range(starts):
        p0 = np.zeros(3) if k == 0 else rng.normal(size=3) * scale
        r = minimize(f, p0, method='Nelder-Mead', options=dict(xatol=1e-12, fatol=1e-14, maxiter=4000))
        r = minimize(f, r.x, method='Nelder-Mead', options=dict(xatol=1e-13, fatol=1e-15, maxiter=4000))
        best = min(best, r.fun)
    return best


def E_of_B(G, N, B):
    m = np.arange(N + 1)
    return np.min(G + B * (m - N / 2))


def sup_over_B(GL, G2L, L, Jp, D, Jz, return_B=False):
    """Exact sup over B of Q(B) = L(E_2L - 2E_L)/M(B), using breakpoints
    (Q is a ratio of piecewise-linear functions, monotone between breakpoints)."""
    bps = {0.0}
    for G, N in ((GL, L), (G2L, 2 * L)):
        for a in range(N + 1):
            for b in range(a + 1, N + 1):
                Bab = (G[a] - G[b]) / (b - a)
                bps.add(Bab)
                bps.add(-Bab)
    J = np.hypot(Jp, D)
    for x in (J + Jz, J - Jz, -(J + Jz), -(J - Jz)):
        bps.add(x)
    best, bestB = -np.inf, None
    for B in sorted(bps):
        num = L * (E_of_B(G2L, 2 * L, B) - 2 * E_of_B(GL, L, B))
        Q = num / half_range_M(Jp, D, Jz, B)
        if Q > best:
            best, bestB = Q, B
    return (best, bestB) if return_B else best


def selftest():
    rng = np.random.default_rng(1)
    for N in (2, 3, 4, 5, 6):
        for _ in range(3):
            Jp, D, Jz, B = rng.normal(size=4)
            Hf = full_ring_H(bond_matrix(Jp, D, Jz, B), N)
            ef = np.linalg.eigvalsh(Hf)[0]
            G = sector_energies(N, Jp, D, Jz)
            es = E_of_B(G, N, B)
            assert abs(ef - es) < 1e-10, (N, ef, es)
            # gauge invariance of the ring energy
            o = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); o = o + o.conj().T
            hg = bond_matrix(Jp, D, Jz, B) + np.kron(o, I2) - np.kron(I2, o) + 0.37 * np.eye(4)
            eg = np.linalg.eigvalsh(full_ring_H(hg, N))[0] - 0.37 * N * (2 if N == 2 else 1) / (2 if N == 2 else 1)
            assert abs(eg - ef) < 1e-9, (N, eg, ef)
    # M optimizer against the compression formula, with a random gauge added
    for _ in range(20):
        Jp, D, Jz, B = rng.normal(size=4)
        o = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); o = o + o.conj().T
        hg = bond_matrix(Jp, D, Jz, B) + np.kron(o, I2) - np.kron(I2, o)
        Mo = M_opt(hg)
        Mh = half_range_M(Jp, D, Jz, B)
        assert abs(Mo - Mh) < 1e-6 * max(1, Mh), (Mo, Mh)
    print("selftest passed: sector ED = brute force (N=2..6), ring gauge invariance, M_opt = half range of (21)")


if __name__ == "__main__":
    selftest()
