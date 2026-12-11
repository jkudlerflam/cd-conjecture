"""Dilute-limit label chain of a ladder label model, from exact two-body data.

Claude Opus 5.5 for Sal Pace, 2026-12-11.

Two-body: for an unlike pair (residues 0 and delta) the low-energy relative problem on a ring of L rungs is a free
particle on (0, L) with one zero-range defect, described by a symmetric 2x2 "length matrix"
    calA = [[A(delta), G], [G, A(-delta)]],   (f_+, f_-) = -calA (f_+', f_-'),
where + is the side with residue 0 on the left of residue delta (ordered difference +delta). calA's eigenvalues are
the even/odd scattering lengths. It is fitted from the 4 lowest Q=0 two-body levels (fit residual reported).
Like pairs: A(0) = a_like from the ground level.

Label chain [heuristic, standard strong-coupling reduction, valid for rho*|a| << 1]: N labels in particle order,
    H_lab = g * sum_i h(i,i+1),   h|ab> = A(b-a)|ab> + G(b-a)|ba>  (a != b),   h|aa> = A(0)|aa>,   g ~ rho^3 > 0.
Sign of G is a gauge choice up to boundary twists (inversion-parity gauge); bosonic sign kept.
"""
import itertools
import numpy as np
from scipy.optimize import least_squares
from scipy import sparse
from scipy.sparse.linalg import eigsh


def det_fn(params, p, L):
    Ap, Am, G = params
    c, s = np.cos(p * L), np.sin(p * L)
    return (1 + G * p * s) * (s + G * p - Am * p * c) - (Ap * p - G * p * c) * (c + Am * p * s)


def kfit(tb, L, delta, nlev=4):
    w = tb.spectrum(L, delta, k=nlev + 1)
    dE = w - 2 * tb.eps_min()
    ps = np.array([tb.p_of(x) for x in dE[:nlev]])
    if delta == 0 or (2 * delta) % tb.m == 0 and False:
        pass
    a_e = (L - np.pi / ps[0]) / 2
    a_o = (L - 2 * np.pi / ps[1]) / 2
    x0 = [(a_e + a_o) / 2, (a_e + a_o) / 2, (a_e - a_o) / 2]
    # scale residuals by p to make them O(1)
    def res(x):
        return np.array([det_fn(x, p, L) for p in ps])
    best = None
    for dx in ([0, 0], [0.5, -0.5], [-0.5, 0.5], [2, -2], [-2, 2]):
        x = [x0[0] + dx[0], x0[1] + dx[1], x0[2]]
        r = least_squares(res, x, xtol=1e-14, ftol=1e-14, gtol=1e-14)
        if best is None or r.cost < best.cost:
            best = r
    return best.x, np.abs(best.fun).max(), (a_e, a_o), ps


def like_length(tb, L):
    w = tb.spectrum(L, 0, k=1)
    p = tb.p_of(w[0] - 2 * tb.eps_min())
    return (L - np.pi / p) / 2


def couplings(tb, L):
    """returns A (len m), G (len m) with A[0]=a_like, A[d], G[d] for d=1..m-1, and fit info."""
    m = tb.m
    A = np.zeros(m); G = np.zeros(m); info = {}
    A[0] = like_length(tb, L)
    for d in range(1, m // 2 + 1):
        x, err, ae_ao, ps = kfit(tb, L, d)
        A[d], A[(-d) % m], G[d] = x
        G[(-d) % m] = x[2]
        info[d] = dict(err=err, a_e_a_o=ae_ao, fit=list(x))
    return A, G, info


# ---------------- label chain ED -----------------
def lc_basis(cont):
    m = len(cont)
    word = sum(([a] * c for a, c in enumerate(cont)), [])
    sts = sorted(set(itertools.permutations(word)))
    return sts


def lc_H(cont, A, G, periodic=True, phi=None):
    m = len(cont)
    sts = lc_basis(cont)
    idx = {s: i for i, s in enumerate(sts)}
    N = len(sts[0])
    R, C, V = [], [], []
    bonds = [(i, i + 1) for i in range(N - 1)] + ([(N - 1, 0)] if periodic else [])
    for ci, s in enumerate(sts):
        d = 0.0
        for i, j in bonds:
            a, b = s[i], s[j]
            d += A[(b - a) % m]
            if a != b:
                s2 = list(s); s2[i], s2[j] = b, a
                amp = G[(b - a) % m]
                if phi is not None and j == 0:
                    amp = amp * np.exp(1j * (phi[a] - phi[b]))
                R.append(idx[tuple(s2)]); C.append(ci); V.append(amp)
        R.append(ci); C.append(ci); V.append(d)
    n = len(sts)
    H = sparse.coo_matrix((V, (R, C)), shape=(n, n)).tocsr()
    return sts, H


def lowest(H, k=1):
    n = H.shape[0]
    if n <= 2000:
        return np.linalg.eigvalsh(H.toarray())[:k]
    return np.sort(eigsh(H, k=k, which='SA', ncv=max(20, 3 * k))[0])


def compositions(N, m):
    for c in itertools.product(range(N + 1), repeat=m):
        if sum(c) == N:
            yield c


def landscape(N, A, G, periodic=True):
    m = len(A)
    out = {}
    seen = set()
    for c in compositions(N, m):
        key = min(tuple(c[i:] + c[:i]) for i in range(m))
        if key in seen:
            continue
        seen.add(key)
        sts, H = lc_H(key, A, G, periodic)
        out[key] = lowest(H, 1)[0]
    return sorted(out.items(), key=lambda kv: kv[1])


def kfit_wall(tb, L, delta, walls, nlev=4):
    """Resolve A(+delta) and A(-delta) separately: Dirichlet wall at relative coordinate r_w (free lengths r_w - b on
    the + side and L - r_w - m - b on the - side; b = common wall offset, fitted). Condition:
    det[diag(tan(p R+)/p, tan(p R-)/p) - calA] = 0. Returns (A+, A-, G, b), max residual."""
    data = []
    for rw in walls:
        w = tb.spectrum(L, delta, k=nlev, wall=rw)
        for x in w[:nlev]:
            data.append((rw, tb.p_of(x - 2 * tb.eps_min())))
    m = tb.m

    def res(x):
        Ap, Am, G, b = x
        out = []
        for rw, p in data:
            Rp, Rm = rw - b, L - rw - m - b
            # multiply through by cos to avoid poles: (sin pR+ - p Ap cos pR+)(sin pR- - p Am cos pR-) - p^2 G^2 cos cos
            cp, sp_ = np.cos(p * Rp), np.sin(p * Rp); cm, sm = np.cos(p * Rm), np.sin(p * Rm)
            out.append((sp_ - p * Ap * cp) * (sm - p * Am * cm) - (p * G) ** 2 * cp * cm)
        return np.array(out)
    A0, err0, ae_ao, _ = kfit(tb, L, delta)
    best = None
    for da in (0, 1, -1, 3, -3):
        for b0 in (0.0, m / 2, -m / 2):
            r = least_squares(res, [A0[0] + da, A0[1] - da, A0[2], b0], xtol=1e-14, ftol=1e-14, gtol=1e-14)
            if best is None or r.cost < best.cost:
                best = r
    return best.x, np.abs(best.fun).max(), A0
