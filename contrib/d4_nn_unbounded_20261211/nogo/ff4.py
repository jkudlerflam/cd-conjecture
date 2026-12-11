"""Quadratic (free-fermion) nearest-neighbour chains with 2m Majoranas per site: c <= rank(B)/2 <= m.

H = (i/4) sum_j [ gamma_j^T A gamma_j + 2 gamma_j^T B gamma_{j+1} ],  A real antisymmetric (2m x 2m), B real (2m x 2m).
Bloch matrix h(k) = i(A + B e^{ik} - B^T e^{-ik}) (Hermitian, spec h(-k) = -spec h(k)).
Checks:
 (1) P(z) = z^r det(A + zB - B^T/z), r = rank B, is a polynomial of degree <= 2r (exponents of the Laurent polynomial
     lie in [-r, r]);
 (2) the number N of zero crossings of the eigenvalue branches over k in (-pi, pi] is <= 2r, so c = N/4 <= r/2 <= m;
 (3) for a few random gapless bonds, the free-fermion interval entanglement S(l) ~ (c/3) log l from the Majorana
     correlation matrix reproduces c = N/4.
m = 2 is the d = 4 case (4 Majoranas per site, the maximum a 4-dimensional site space can carry).
Runtime ~1 min.
"""
import numpy as np

rng = np.random.default_rng(7)

def bloch(A, B, k):
    return 1j * (A + B * np.exp(1j * k) - B.T * np.exp(-1j * k))

def crossings(A, B, tol=1e-6):
    """N = sum over zeros k0 of det h on the circle of dim ker h(k0) (number of vanishing branches), and
    Z = number of roots of P(z) = z^r det(A + zB - B^T/z) on |z| = 1 counted with multiplicity."""
    m2 = A.shape[0]
    n = 128
    z = np.exp(2j * np.pi * np.arange(n) / n)
    vals = np.array([np.linalg.det(A + zz * B - B.T / zz) for zz in z])
    co = np.fft.fft(vals) / n                       # coefficient of z^e at index e mod n
    if np.abs(co).max() < 1e-12:
        return None, None                           # det identically zero: flat zero band
    coef = np.array([co[e % n] for e in range(m2, -m2 - 1, -1)])   # z^{m2} ... z^{-m2}
    coef = np.real_if_close(coef)
    while abs(coef[0]) < 1e-10 * np.abs(coef).max():
        coef = coef[1:]
    roots = np.roots(coef)
    on = roots[np.abs(np.abs(roots) - 1) < 2e-3]
    Z = len(on)
    ks = []
    for a in np.sort(np.angle(on)):
        if not ks or abs(np.exp(1j * a) - np.exp(1j * ks[-1])) > 1e-2:
            ks.append(a)
    if len(ks) > 1 and abs(np.exp(1j * ks[0]) - np.exp(1j * ks[-1])) < 1e-2:
        ks.pop()
    N = 0
    for k in ks:
        # refine k0 by minimising |det h| locally, then count vanishing eigenvalues
        kk = np.linspace(k - 1e-2, k + 1e-2, 2001)
        k0 = kk[np.argmin([abs(np.linalg.det(bloch(A, B, x))) for x in kk])]
        w = np.linalg.eigvalsh(bloch(A, B, k0))
        N += int(np.sum(np.abs(w) < 1e-3 * max(1, np.abs(w).max())))
    return N, Z

def laurent_degree(A, B):
    """numerically get exponents of det(A + zB - B^T/z) by sampling on a circle and FFT."""
    n = 64
    z = np.exp(2j * np.pi * np.arange(n) / n)
    vals = np.array([np.linalg.det(A + zz * B - B.T / zz) for zz in z])
    co = np.fft.fft(vals) / n
    nz = [((e + n // 2) % n) - n // 2 for e in range(n) if abs(co[e]) > 1e-9 * max(1, abs(co).max())]
    return min(nz), max(nz)

def entropy_c(A, B, L=400, ls=(20, 40, 80, 160)):
    m2 = A.shape[0]
    ks = 2 * np.pi * np.arange(L) / L + np.pi / L
    # ground-state Majorana correlation <gamma_{j a} gamma_{l b}> = delta - (Gamma) ; Gamma(k) = -sign(h(k)) restricted
    G = np.zeros((L, m2, m2), complex)
    for t, k in enumerate(ks):
        w, U = np.linalg.eigh(bloch(A, B, k))
        G[t] = U @ np.diag(-np.sign(w)) @ U.conj().T
    # real-space: Gamma_{j-l} = (1/L) sum_k e^{ik(j-l)} G(k)
    def block(l):
        M = np.zeros((l * m2, l * m2), complex)
        for dj in range(-l + 1, l):
            g = np.einsum('t,tab->ab', np.exp(1j * ks * dj), G) / L
            for j in range(max(0, dj), min(l, l + dj)):
                lcol = j - dj
                M[j * m2:(j + 1) * m2, lcol * m2:(lcol + 1) * m2] = g
        nu = np.linalg.eigvalsh((M + M.conj().T) / 2)
        p = np.clip((1 + nu) / 2, 1e-15, 1 - 1e-15)
        return -0.5 * np.sum(p * np.log(p) + (1 - p) * np.log(1 - p))
    S = [block(l) for l in ls]
    # slope of S vs log(chord length)
    x = np.log(L / np.pi * np.sin(np.pi * np.array(ls) / L))
    return 3 * np.polyfit(x, S, 1)[0]

def rand_bond(m, rB=None):
    X = rng.normal(size=(2 * m, 2 * m)); A = X - X.T
    B = rng.normal(size=(2 * m, 2 * m))
    if rB is not None:
        B = rng.normal(size=(2 * m, rB)) @ rng.normal(size=(rB, 2 * m))
    return A, B

if __name__ == '__main__':
    worst = 0; hist = {}
    for m in (1, 2, 3):
        for t in range(300):
            rB = int(rng.integers(1, 2 * m + 1))
            A, B = rand_bond(m, rB)
            r = np.linalg.matrix_rank(B)
            lo, hi = laurent_degree(A, B)
            assert -r <= lo and hi <= r, (lo, hi, r)
            N, Z = crossings(A, B)
            assert N <= Z <= 2 * r, (N, Z, r)
            hist[(m, N)] = hist.get((m, N), 0) + 1
    print('Laurent exponents within [-rank B, rank B] and N <= Z <= 2 rank B: all 900 random bonds OK')
    print('histogram (m, N crossings): count ->', dict(sorted(hist.items())))
    # saturation at m=2: two decoupled XX chains (complex hopping c_{j,s}^dag c_{j+1,s} + h.c.) -> N = 8, c = 2
    # Majorana form of -t(c_j^dag c_{j+1} + h.c.), c = (g1 + i g2)/2: B = (t/2) [[0,1],[-1,0]] per species
    b = 0.5 * np.array([[0, 1], [-1, 0]])
    B2 = np.kron(np.eye(2), b); A2 = np.zeros((4, 4))
    print('two XX chains: (N, Z) =', crossings(A2, B2), ' c(entropy) =', round(entropy_c(A2, B2), 3))
    for t in range(4):
        A, B = rand_bond(2)
        N, Z = crossings(A, B)
        if N:
            print('random m=2 bond: N =', N, ' N/4 =', N / 4, ' c(entropy) =', round(entropy_c(A, B), 3))
