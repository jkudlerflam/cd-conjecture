"""Interacting test of the parameter-free twist relation (README eq. (16)):

    |<0_2L | 0_L (x) 0_L>|^2 / Tr rho_r^2 (L ring)  ->  [2 sin(pi r/L)]^(c/4),     r = L/2:  2^(c/4),

together with the seam energy q_L, the doubling defect D(L), and estimates of the Renyi-2 length eps_2 and of
kappa = 4 q eps_2 / (c v) for the XXZ chain.  Sparse exact diagonalization, S^z = 0 sector for XXZ.

The half-ring purity carries the known parity-odd correction ~ (-1)^r r^(-K), so the estimator also averages the
two neighbouring cuts r = L/2 and r = L/2 - 1 (column "c_avg").

Usage: python3 universal_ratio_ed.py [Lmax]      default Lmax = 12 (2L = 24): about 6.5 minutes on 6 threads, a few GB
                                                 Lmax = 10: about 30 seconds
Writes universal_ratio_ed.json.
"""
import os, sys, json, time
for v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "6")
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy import integrate

Lmax = int(sys.argv[1]) if len(sys.argv) > 1 else 12

def popcount(x):
    x = x.copy(); c = np.zeros(x.shape, dtype=np.int8)
    while np.any(x):
        c += (x & 1).astype(np.int8); x >>= 1
    return c

_cache = {}
def xxz_ground(n, Delta):
    """Ground state of the XXZ ring sum (SxSx + SySy + Delta SzSz) in the S^z = 0 sector. Returns E, states, vector."""
    key = (n, Delta)
    if key in _cache:
        return _cache[key]
    allst = np.arange(2 ** n, dtype=np.int64)
    states = allst[popcount(allst) == n // 2]
    del allst
    dim = len(states)
    diag = np.zeros(dim)
    rows = []; cols = []
    for i in range(n):
        j = (i + 1) % n
        bi = (states >> i) & 1; bj = (states >> j) & 1
        diag += Delta * 0.25 * np.where(bi == bj, 1.0, -1.0)
        sel = np.nonzero(bi != bj)[0]
        flipped = states[sel] ^ ((1 << i) | (1 << j))
        rows.append(sel.astype(np.int32)); cols.append(np.searchsorted(states, flipped).astype(np.int32))
    rows = np.concatenate(rows); cols = np.concatenate(cols)
    H = sp.csr_matrix((np.full(len(rows), 0.5), (rows, cols)), shape=(dim, dim)) + sp.diags(diag)
    del rows, cols
    if dim <= 2000:
        e, v = np.linalg.eigh(H.toarray()); E, psi = e[0], v[:, 0]
    else:
        e, v = spla.eigsh(H, k=1, which='SA', tol=1e-12, ncv=24)
        E, psi = e[0], v[:, 0]
    _cache[key] = (E, states, psi)
    return _cache[key]

def purity_sector(states, psi, n, r):
    """Tr rho_A^2 for A = sites 0..r-1 (low bits)."""
    a = states & ((1 << r) - 1); b = states >> r
    M = np.zeros((2 ** r, 2 ** (n - r)))
    M[a, b] = psi
    if r <= n - r:
        R = M @ M.T
    else:
        R = M.T @ M
    return float(np.sum(R * R))

def xxz_exact(Delta):
    """Bethe-ansatz e_0 and v for sum (SxSx + SySy + Delta SzSz), -1 < Delta <= 1  [recalled formulas, checked against ED trend]."""
    if abs(Delta - 1) < 1e-12:
        return 0.25 - np.log(2), np.pi / 2
    g = np.arccos(Delta)
    f = lambda x: np.sin(g) / (2 * np.cosh(np.pi * x) * (np.cosh(2 * g * x) - np.cos(g)))
    e0 = Delta / 4 - np.sin(g) * 2 * integrate.quad(f, 0, 40)[0]
    return e0, np.pi * np.sin(g) / (2 * g)

out = []
print("XXZ rings: seam overlap against the half-ring purity.  c = 1, prediction p0/Tr rho^2_{L/2} -> 2^(1/4) = %.5f" % 2 ** 0.25)
for Delta in (-0.5, 0.0, 0.5, 1.0):
    e0, v = xxz_exact(Delta)
    A = v                       # c = 1
    print("\nDelta = %+.1f :  e_0 = %.8f, v = %.6f, q_inf = -2 e_0 = %.6f, M = 1/2, pi A/4 = %.6f" % (Delta, e0, v, -2 * e0, np.pi * A / 4))
    print("   L    L D(L)      q_L       p0          Tr rho^2_{L/2}   ratio     c_est = 4 ln(ratio)/ln 2    c_avg (cuts L/2, L/2-1)")
    for L in range(4, Lmax + 1, 2):
        t0 = time.time()
        EL, stL, psiL = xxz_ground(L, Delta)
        E2, st2, psi2 = xxz_ground(2 * L, Delta)
        # seam state in the 2L basis
        a = stL[:, None] + (stL[None, :] << L)
        idx = np.searchsorted(st2, a.ravel())
        ov = float(np.dot(psi2[idx], np.outer(psiL, psiL).ravel()))
        p0 = ov ** 2
        pur = purity_sector(stL, psiL, L, L // 2)
        pur1 = purity_sector(stL, psiL, L, L // 2 - 1)
        ratio = p0 / pur
        num = np.log(p0) - 0.5 * (np.log(pur) + np.log(pur1))
        den = 0.5 * (np.log(2.0) + np.log(2 * np.sin(np.pi * (L // 2 - 1) / L)))
        row = dict(model="XXZ", Delta=Delta, L=L, E_L=EL, E_2L=E2, LD=L * (E2 - 2 * EL), q_L=-2 * EL / L, p0=p0, purity_half=pur,
                   ratio=ratio, c_est=4 * np.log(ratio) / np.log(2), c_avg=4 * num / den)
        out.append(row)
        print("  %3d  %.6f  %.6f  %.6f  %.6f  %.5f  %.4f  %.4f   (%.0f s)" % (L, row["LD"], row["q_L"], p0, pur, ratio, row["c_est"], row["c_avg"], time.time() - t0))
    # Renyi-2 length from larger single rings (the 2L rings already diagonalized) and the shape factor kappa
    for n in sorted({2 * L for L in range(4, Lmax + 1, 2)} | {L for L in range(4, Lmax + 1, 2)}):
        if n < 12:
            continue
        E, st, psi = xxz_ground(n, Delta)
        pur = purity_sector(st, psi, n, n // 2); pur1 = purity_sector(st, psi, n, n // 2 - 1)
        # eps2 from Tr rho_r^2 = [pi eps2 / (n sin(pi r/n))]^(1/4), geometric mean of the two cuts (cancels the parity-odd term)
        eps2 = np.sqrt((n / np.pi) * pur ** 4 * (n / np.pi) * np.sin(np.pi * (n // 2 - 1) / n) * pur1 ** 4)
        out.append(dict(model="XXZ", Delta=Delta, ring=n, purity_half=pur, eps2_est=eps2, kappa_est=4 * (-2 * e0) * eps2 / v))
        print("   ring %2d: eps2_est = %.5f sites, kappa_est = 4 q eps2/(c v) = %.4f, Lambda = v/eps2 = %.2f, c Lambda/(4 q) = %.3f" % (n, eps2, 4 * (-2 * e0) * eps2 / v, v / eps2, v / eps2 / (4 * -2 * e0)))
    _cache.clear()

# ---------------------------------------------------------------- critical transverse-field Ising ring, c = 1/2
print("\ncritical Ising ring H = -sum (Z Z + X), c = 1/2, v = 2: prediction p0/Tr rho_r^2 -> [2 sin(pi r/L)]^(1/8), r = floor(L/2)")
def tfim_ground(n):
    dim = 2 ** n
    s = np.arange(dim, dtype=np.int64)
    diag = np.zeros(dim)
    for i in range(n):
        j = (i + 1) % n
        diag -= np.where(((s >> i) & 1) == ((s >> j) & 1), 1.0, -1.0)
    del s
    def mv(x):
        y = diag * x
        xt = x.reshape((2,) * n)
        for i in range(n):
            y -= np.flip(xt, axis=i).reshape(dim)
        return y
    if dim <= 4096:
        Hm = np.array([mv(np.eye(dim)[:, a]) for a in range(dim)])
        e, v = np.linalg.eigh(Hm); return e[0], v[:, 0]
    e, v = spla.eigsh(spla.LinearOperator((dim, dim), matvec=mv, dtype=float), k=1, which='SA', tol=1e-12, ncv=20)
    return e[0], v[:, 0]

print("   L    L D(L)   (pi A/4 = %.5f)   p0         Tr rho_r^2    ratio     c_est" % (np.pi / 4))
for L in range(4, min(Lmax, 11) + 1):
    EL, psiL = tfim_ground(L)
    E2, psi2 = tfim_ground(2 * L)
    # axis 0 of reshape((2,)*n) is the most significant bit: site ordering is immaterial for a ring as long as it is consistent
    ov = float(np.dot(psi2, np.kron(psiL, psiL)))
    p0 = ov ** 2
    r = L // 2
    Mx = psiL.reshape(2 ** r, 2 ** (L - r)); R = Mx @ Mx.T
    pur = float(np.sum(R * R))
    ratio = p0 / pur
    c_est = 4 * np.log(ratio) / np.log(2 * np.sin(np.pi * r / L))
    out.append(dict(model="TFIM", L=L, LD=L * (E2 - 2 * EL), p0=p0, purity=pur, ratio=ratio, c_est=c_est))
    print("  %3d  %.6f   %.6f  %.6f  %.5f  %.4f" % (L, L * (E2 - 2 * EL), p0, pur, ratio, c_est))

# ---------------------------------------------------------------- SU(3) swap ring, c = 2 (lengths multiple of 3 only: one usable point)
print("\nSU(3) swap ring H = sum P_{x,x+1}, c = 2, v = 2 pi/3: prediction p0/Tr rho_r^2 -> [2 sin(pi r/L)]^(1/2)")
def su3_ground(n):
    dim = 3 ** n
    def mv(x):
        xt = x.reshape((3,) * n); y = np.zeros_like(xt)
        for i in range(n):
            y += np.swapaxes(xt, i, (i + 1) % n)
        return y.reshape(dim)
    if dim <= 800:
        Hm = np.array([mv(np.eye(dim)[:, a]) for a in range(dim)])
        e, v = np.linalg.eigh(Hm); return e[0], v[:, 0]
    e, v = spla.eigsh(spla.LinearOperator((dim, dim), matvec=mv, dtype=float), k=1, which='SA', tol=1e-12, ncv=20)
    return e[0], v[:, 0]
for L in (3, 6):
    EL, psiL = su3_ground(L); E2, psi2 = su3_ground(2 * L)
    p0 = float(np.dot(psi2, np.kron(psiL, psiL))) ** 2
    for r in sorted({L // 2, (L + 1) // 2, L // 3}):
        Mx = psiL.reshape(3 ** r, 3 ** (L - r)); R = Mx @ Mx.T; pur = float(np.sum(R * R))
        c_est = 4 * np.log(p0 / pur) / np.log(2 * np.sin(np.pi * r / L))
        out.append(dict(model="SU3", L=L, r=r, LD=L * (E2 - 2 * EL), p0=p0, purity=pur, ratio=p0 / pur, c_est=c_est))
        print("  L=%d r=%d:  L D = %.5f (pi A/4 = %.5f), p0 = %.6f, Tr rho_r^2 = %.6f, ratio = %.5f, target %.5f, c_est = %.3f"
              % (L, r, L * (E2 - 2 * EL), np.pi * (4 * np.pi / 3) / 4, p0, pur, p0 / pur, (2 * np.sin(np.pi * r / L)) ** 0.5, c_est))

json.dump(out, open("universal_ratio_ed.json", "w"), indent=1, default=float)
