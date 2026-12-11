"""cfit -- central-charge estimators for 1D critical chains, with honest error bars.

Part of contrib/c_numerics_20261211/pipeline (see README.md there for the calibration).
Only numpy and scipy are required.  All entropies are von Neumann entropies in nats.

Estimators
----------
Open chain (L sites, cut after site x = 1..L-1):
    open_fit(S, L, x, ...)       one Calabrese-Cardy fit S = (c/6) log[(2L/pi) sin(pi x/L)] + b (+ oscillations)
    c_open(S, L, x, ...)         battery of open fits (window x method) -> central value, stat, sys error
    c_doubling(S_L_half, S_halfL_quarter)
                                 c = 6 [S_L(L/2) - S_{L/2}(L/4)] / log 2
    c_doubling_avg(S_L, x_L, L, S_h, x_h)   same, averaged over the central half of the cuts (recommended)
    extrapolate_c(Ls, cs)        L -> inf of fixed-L estimates with 1/L and 1/log L drift laws
Ring (periodic, L sites, block of x sites):
    ring_fit / c_ring            S = (c/3) log[(L/pi) sin(pi x/L)] + b
Infinite chain / iDMRG:
    c_fes(S, xi)                 finite-entanglement scaling S = (c/6) log xi + b over bond dimensions
    c_block_infinite(S, ell)     S = (c/3) log ell + b for a block of ell sites in an infinite chain
Finite-size spectrum:
    casimir_fit(L, E0, bc)       returns the Casimir amplitude  A = sum_a c_a v_a  (NOT c, unless all v_a equal)
    velocity_from_gaps(L, dE, q) v = dE/q for an excitation at momentum q (extrapolated in 1/L^2)
    tower_velocities(L, E, E0)   cluster (E-E0) L/(2 pi) of the momentum-2pi/L tower into distinct velocities

Free fermions (exact, Peschel):
    ff_hopping_matrix(L, blocks, bc)       single-particle h for a multi-orbital, finite-range hopping model
    ff_ground_correlation(h, mu)           C_ij = <c_i^dag c_j> of the Fermi sea (eps < mu)
    ff_entropy(C, modes)                   entanglement entropy of a set of modes
    ff_profile(C, norb, cuts)              S(x) for blocks of the first x unit cells
    ff_infinite_block(intervals, ell)      exact Toeplitz entropy of ell sites in an infinite chain with a
                                           Fermi sea given as k-intervals
    poly_band_blocks(kF, scale)            one-band dispersion A prod_j (cos k - cos k_j): Fermi pairs at +-k_j

Conventions [exact, standard CFT]:
    open:   S(x) = (c/6) log[(2L/pi) sin(pi x/L)] + b' (one boundary entropy absorbed in b')
    ring:   S(x) = (c/3) log[(L/pi) sin(pi x/L)] + b
    PBC:    E0(L) = e L - pi A /(6 L) + ...,   A = sum over modes c_a v_a  (c_a counts both chiralities)
    OBC:    E0(L) = e L + f - pi A /(24 L) + ...
"""

from __future__ import annotations

import itertools
import warnings
from dataclasses import dataclass, field

import numpy as np

LOG2 = np.log(2.0)


# ----------------------------------------------------------------------------------------------------
# generic linear least squares with a covariance estimate
# ----------------------------------------------------------------------------------------------------
def _lsq(A, y):
    """Least squares; returns (coef, stderr, rms residual).  The stderr is the textbook one from the
    residual variance; for deterministic data (DMRG, exact) it measures lack of fit, not noise."""
    A = np.asarray(A, float)
    y = np.asarray(y, float)
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ coef
    dof = max(len(y) - A.shape[1], 1)
    s2 = float(r @ r) / dof
    try:
        cov = s2 * np.linalg.inv(A.T @ A)
        err = np.sqrt(np.abs(np.diag(cov)))
    except np.linalg.LinAlgError:
        err = np.full(A.shape[1], np.nan)
    return coef, err, np.sqrt(float(r @ r) / len(y))


@dataclass
class CEstimate:
    """Result of a combined estimator: c = value +- stat (fit) +- sys (spread over methods/windows)."""
    value: float
    stat: float
    sys: float
    details: list = field(default_factory=list)

    @property
    def err(self):
        return float(np.hypot(self.stat, self.sys))

    def __repr__(self):
        return f"c = {self.value:.4f} +- {self.stat:.4f} (stat) +- {self.sys:.4f} (sys)"


# ----------------------------------------------------------------------------------------------------
# open chain
# ----------------------------------------------------------------------------------------------------
def chord_open(x, L):
    x = np.asarray(x, float)
    return np.log((2 * L / np.pi) * np.sin(np.pi * x / L))


def chord_ring(x, L):
    x = np.asarray(x, float)
    return np.log((L / np.pi) * np.sin(np.pi * x / L))


def detect_osc_freqs(S, x, chord, prefac, nfreq=2):
    """Guess oscillation wavevectors q (in [0, pi]) from the periodogram of residuals of a plain fit.
    Requires x to be (mostly) consecutive integers."""
    A = np.c_[chord / prefac, np.ones_like(chord)]
    coef, _, _ = _lsq(A, S)
    r = S - A @ coef
    qs = np.linspace(0.02, np.pi, 2000)
    P = np.abs(np.exp(1j * np.outer(qs, x)) @ r) ** 2
    out = []
    for _ in range(nfreq):
        i = int(np.argmax(P))
        if P[i] <= 1e-30:
            break
        out.append(qs[i])
        P[np.abs(qs - qs[i]) < 4 * np.pi / max(len(x), 8)] = 0
    return out


def open_fit(S, L, x, window=0.0, method="all", osc_q=None, osc_power=1.0, geometry="open"):
    """One Calabrese-Cardy fit.

    S, x : entropies and cut positions (x = number of sites on the left / block length)
    window : discard x < window*L and x > (1-window)*L (central window); window in [0, 0.45]
    method : 'all'   plain fit of all points in the window
             'even'  only even x;  'odd' only odd x;  'evenodd' mean of the even and odd fits
             'smooth' fit the 3-point average (S(x-1)+2S(x)+S(x+1))/4 (kills (-1)^x exactly at q=pi)
             'osc'   add terms cos(q x)/chord^p and sin(q x)/chord^p for each q in osc_q
                     (osc_q=None -> q = pi, i.e. a (-1)^x term), chord = (2L/pi) sin(pi x/L)
    geometry : 'open' (c/6) or 'ring' (c/3)
    Returns (c, stat_err, rms_residual).
    """
    S = np.asarray(S, float)
    x = np.asarray(x)
    if method == "evenodd":  # mean of the separate even-x and odd-x fits (their parity biases cancel)
        fe = open_fit(S, L, x, window, "even", geometry=geometry)
        fo = open_fit(S, L, x, window, "odd", geometry=geometry)
        return (fe[0] + fo[0]) / 2, np.hypot(fe[1], fo[1]) / 2, max(fe[2], fo[2])
    if geometry == "open":
        X, pref = chord_open(x, L), 6.0
    else:
        X, pref = chord_ring(x, L), 3.0
    m = (x >= window * L) & (x <= (1 - window) * L) & (x > 0) & (x < L)
    if method == "even":
        m &= (x % 2 == 0)
    elif method == "odd":
        m &= (x % 2 == 1)
    if method == "smooth":
        lut = dict(zip(x.tolist(), S.tolist()))
        keep = [i for i in np.nonzero(m)[0] if (x[i] - 1) in lut and (x[i] + 1) in lut]
        Ss = np.array([(lut[x[i] - 1] + 2 * lut[x[i]] + lut[x[i] + 1]) / 4 for i in keep])
        # second-order correction of the smooth part is O(1/x^2): negligible in the window
        A = np.c_[X[keep] / pref, np.ones(len(keep))]
        if len(keep) < 3:
            return np.nan, np.nan, np.nan
        coef, err, rms = _lsq(A, Ss)
        return coef[0], err[0], rms
    cols = [X[m] / pref, np.ones(m.sum())]
    if method == "osc":
        qs = [np.pi] if osc_q is None else list(osc_q)
        damp = np.exp(-osc_power * X[m])
        for q in qs:
            cols.append(np.cos(q * x[m]) * damp)
            if abs(q - np.pi) > 1e-9:
                cols.append(np.sin(q * x[m]) * damp)
    if m.sum() < 4 * len(cols):  # refuse ill-conditioned fits (too few cuts per parameter)
        return np.nan, np.nan, np.nan
    coef, err, rms = _lsq(np.array(cols).T, S[m])
    return coef[0], err[0], rms


def c_open(S, L, x, windows=(0.0, 0.1, 0.2, 0.3), methods=("evenodd", "smooth", "osc"),
           osc_q="auto", nfreq=2, geometry="open", combine="median"):
    """Battery of open (or ring) fits.  Central value = median over (window, method) combos;
    sys = half-width of the central 68% (16th-84th percentile) of the combos, which is robust to a single
    ill-conditioned combo; the full list is in .details; stat = median fit stderr.
    osc_q='auto' detects the oscillation wavevectors from the residual periodogram."""
    S = np.asarray(S, float)
    x = np.asarray(x)
    if isinstance(osc_q, str) and osc_q == "auto":
        X = chord_open(x, L) if geometry == "open" else chord_ring(x, L)
        osc_q = detect_osc_freqs(S, x, X, 6.0 if geometry == "open" else 3.0, nfreq=nfreq)
        if not osc_q:
            osc_q = None
    rows = []
    for w, meth in itertools.product(windows, methods):
        c, e, rms = open_fit(S, L, x, window=w, method=meth, osc_q=osc_q, geometry=geometry)
        if np.isfinite(c):
            rows.append(dict(window=w, method=meth, c=c, stat=e, rms=rms))
    if not rows:
        return CEstimate(np.nan, np.nan, np.nan, rows)
    cs = np.array([r["c"] for r in rows])
    val = float(np.median(cs)) if combine == "median" else float(np.mean(cs))
    sys = float((np.percentile(cs, 84) - np.percentile(cs, 16)) / 2)
    return CEstimate(val, float(np.median([r["stat"] for r in rows])), sys, rows)


def extrapolate_c(Ls, cs):
    """Extrapolate fixed-L estimates c(L) to L -> inf with two drift laws, c(L) = c_inf + a/L and
    c(L) = c_inf + a/log(L) (the latter mimics marginal log corrections).  value +- sys is the midpoint and
    half-width of the band spanned by both extrapolations and the largest-L estimate (deliberately
    conservative).  Needs >= 3 sizes."""
    Ls = np.asarray(Ls, float); cs = np.asarray(cs, float)
    a1, e1, _ = _lsq(np.c_[np.ones_like(Ls), 1 / Ls], cs)
    a2, e2, _ = _lsq(np.c_[np.ones_like(Ls), 1 / np.log(Ls)], cs)
    lo = min(a1[0], a2[0], cs[np.argmax(Ls)]); hi = max(a1[0], a2[0], cs[np.argmax(Ls)])
    return CEstimate(float((lo + hi) / 2), float(max(e1[0], e2[0])), float((hi - lo) / 2),
                     [dict(law="1/L", c=a1[0]), dict(law="1/logL", c=a2[0]), dict(law="Lmax", c=cs[np.argmax(Ls)])])


def c_ring(S, L, x, **kw):
    kw.setdefault("geometry", "ring")
    return c_open(S, L, x, **kw)


def ring_fit(S, L, x, **kw):
    return open_fit(S, L, x, geometry="ring", **kw)


def c_doubling(S_L_half, S_halfL_quarter):
    """c = 6 [S_L(L/2) - S_{L/2}(L/4)] / log 2 (open chains, same boundary conditions).
    Use L divisible by 8 so that both cuts have the same parity (same Friedel-oscillation sign)."""
    return 6.0 * (S_L_half - S_halfL_quarter) / LOG2


def c_doubling_avg(S_L, x_L, L, S_h, x_h, lo=0.25, hi=0.75):
    """Window-averaged size doubling: c = 6 (<S_L> - <S_{L/2}>) / (<X_L> - <X_{L/2}>), averages over cuts with
    lo <= x/L <= hi, X = chord_open.  Reduces to c_doubling for a single mid cut; averaging over many cuts
    suppresses incommensurate Friedel oscillations that bias the single-cut version."""
    x_L = np.asarray(x_L); x_h = np.asarray(x_h)
    mL = (x_L >= lo * L) & (x_L <= hi * L)
    mh = (x_h >= lo * L / 2) & (x_h <= hi * L / 2)
    num = np.mean(np.asarray(S_L)[mL]) - np.mean(np.asarray(S_h)[mh])
    den = np.mean(chord_open(x_L[mL], L)) - np.mean(chord_open(x_h[mh], L // 2))
    return 6.0 * num / den


def c_doubling_series(Ls, S_mid):
    """Given a dict/arrays of open-chain mid-cut entropies S_L(L/2) and S_L(L/4) is not needed:
    S_{L/2}(L/4) is the mid-cut entropy of the chain of length L/2.  Ls must contain L and L/2.
    Returns list of (L, c_doubling(L))."""
    d = dict(zip(Ls, S_mid))
    return [(L, c_doubling(d[L], d[L // 2])) for L in sorted(d) if L // 2 in d and L % 2 == 0]


# ----------------------------------------------------------------------------------------------------
# infinite chain: block entropy and finite-entanglement scaling
# ----------------------------------------------------------------------------------------------------
def c_block_infinite(S, ell, drop=(0, 1, 2)):
    """S(ell) = (c/3) log ell + b for an ell-site block in an infinite chain.  sys from dropping the
    smallest 0,1,2 points; also returns local slope c(ell) = 3 dS/dlog ell between consecutive points."""
    S = np.asarray(S, float)
    ell = np.asarray(ell, float)
    vals, errs = [], []
    for k in drop:
        if len(S) - k < 3:
            continue
        coef, err, _ = _lsq(np.c_[np.log(ell[k:]) / 3, np.ones(len(ell) - k)], S[k:])
        vals.append(coef[0]); errs.append(err[0])
    vals = np.array(vals)
    return CEstimate(float(vals[-1]), float(errs[-1]), float(np.ptp(vals) / 2) if len(vals) > 1 else 0.0)


def local_slope(S, ell, pref=3.0):
    """pref * dS/dlog(ell) between consecutive points (pref=3 infinite/ring, 6 open)."""
    S = np.asarray(S, float); ell = np.asarray(ell, float)
    return np.sqrt(ell[1:] * ell[:-1]), pref * np.diff(S) / np.diff(np.log(ell))


def c_fes(S, xi, drop=(0, 1, 2)):
    """Finite-entanglement scaling across bond dimensions (iDMRG/VUMPS): S = (c/6) log xi + b.
    sys = half-spread when dropping the 0,1,2 smallest-chi points (crossover from the non-scaling regime).
    The fit is in log xi, so the dominant bias is the correction to scaling at small chi."""
    S = np.asarray(S, float)
    xi = np.asarray(xi, float)
    vals, errs = [], []
    for k in drop:
        if len(S) - k < 2:
            continue
        A = np.c_[np.log(xi[k:]) / 6, np.ones(len(xi) - k)]
        coef, err, _ = _lsq(A, S[k:])
        vals.append(coef[0]); errs.append(err[0] if len(S) - k > 2 else 0.0)
    vals = np.array(vals)
    return CEstimate(float(vals[-1]), float(errs[-1]), float(np.ptp(vals) / 2) if len(vals) > 1 else 0.0)


def kappa_pollmann(c):
    """xi ~ chi^kappa, kappa = 6 / (c (sqrt(12/c) + 1))  (Pollmann et al. 2009) [recalled]."""
    return 6.0 / (c * (np.sqrt(12.0 / c) + 1.0))


# ----------------------------------------------------------------------------------------------------
# finite-size spectrum
# ----------------------------------------------------------------------------------------------------
def casimir_fit(L, E0, bc="periodic", extra=(3,), fit_const=None, drop=(0, 1, 2)):
    """Fit E0(L) = e L + f + g/L + sum_{p in extra} h_p / L^p and return the Casimir amplitude
        A = -6 g / pi   (periodic)      A = -24 g / pi   (open)
    with A = sum_a c_a v_a.  This is c only if every mode has velocity v and you divide by v.
    fit_const: whether to fit f (default: False for periodic, True for open).
    sys = half spread over dropping the 0..2 smallest L and over extra in {(), extra}.
    Returns CEstimate for A (value), plus details with e."""
    L = np.asarray(L, float)
    E0 = np.asarray(E0, float)
    if fit_const is None:
        fit_const = (bc != "periodic")
    pref = -6.0 / np.pi if bc == "periodic" else -24.0 / np.pi
    rows = []
    for k in drop:
        for ex in ((), tuple(extra)):
            Ls, Es = L[k:], E0[k:]
            cols = [Ls]
            if fit_const:
                cols.append(np.ones_like(Ls))
            cols.append(1.0 / Ls)
            for p in ex:
                cols.append(Ls ** (-float(p)))
            if len(Ls) <= len(cols):
                continue
            coef, err, rms = _lsq(np.array(cols).T, Es)
            ig = 2 if fit_const else 1
            rows.append(dict(drop=k, extra=ex, A=pref * coef[ig], stat=abs(pref) * err[ig], e=coef[0], rms=rms))
    As = np.array([r["A"] for r in rows])
    best = rows[0] if len(rows) == 1 else min(rows, key=lambda r: (len(r["extra"]) == 0, -r["drop"]))
    # central value: richest model with the most points (drop=0, extra) when available
    cand = [r for r in rows if r["drop"] == 0 and r["extra"]] or rows
    best = cand[0]
    return CEstimate(float(best["A"]), float(best["stat"]), float(np.ptp(As) / 2), rows)


def velocity_from_gaps(L, dE, q=None, extrapolate=True):
    """v = dE / q for an excitation of momentum q (default q = 2 pi / L on a ring).
    With several L, extrapolate v(L) = v + a/L^2 (sys = |v_extrap - v(Lmax)|)."""
    L = np.atleast_1d(np.asarray(L, float))
    dE = np.atleast_1d(np.asarray(dE, float))
    q = 2 * np.pi / L if q is None else np.atleast_1d(q)
    v = dE / q
    if not extrapolate or len(L) < 3:
        return CEstimate(float(v[-1]), 0.0, 0.0, list(v))
    coef, err, _ = _lsq(np.c_[np.ones_like(L), L ** -2.0], v)
    return CEstimate(float(coef[0]), float(err[0]), float(abs(coef[0] - v[np.argmax(L)])), list(v))


def tower_velocities(L, E, E0, rtol=0.15):
    """Distinct velocities in the momentum-(2 pi/L) tower: given excitation energies E (at momentum 2pi/L,
    ring of length L), return the cluster centres of (E - E0) L / (2 pi).  Each U(1) mode (Dirac fermion /
    compact boson) contributes one level v_a at this momentum (its current / particle-hole state)."""
    w = np.sort((np.asarray(E, float) - E0) * L / (2 * np.pi))
    clusters = [[w[0]]]
    for a in w[1:]:
        if abs(a - np.mean(clusters[-1])) <= rtol * abs(np.mean(clusters[-1])):
            clusters[-1].append(a)
        else:
            clusters.append([a])
    return [(float(np.mean(cl)), len(cl)) for cl in clusters]


# ----------------------------------------------------------------------------------------------------
# free fermions (Peschel)
# ----------------------------------------------------------------------------------------------------
def ff_hopping_matrix(L, blocks, bc="open"):
    """Single-particle Hamiltonian H = sum_{i, r} c_i^dag T_r c_{i+r} + h.c. (r>0) + c_i^dag T_0 c_i.
    blocks: dict r -> (norb x norb) array (or scalar for norb=1); T_0 must be Hermitian.
    bc: 'open' | 'periodic' | 'antiperiodic'.  Mode index = i*norb + a."""
    blocks = {r: np.atleast_2d(np.asarray(T, complex)) for r, T in blocks.items()}
    norb = next(iter(blocks.values())).shape[0]
    h = np.zeros((L * norb, L * norb), complex)
    for r, T in blocks.items():
        for i in range(L):
            j = i + r
            phase = 1.0
            if j >= L:
                if bc == "open":
                    continue
                phase = 1.0 if bc == "periodic" else -1.0
                j -= L
            sl_i = slice(i * norb, (i + 1) * norb)
            sl_j = slice(j * norb, (j + 1) * norb)
            if r == 0:
                h[sl_i, sl_i] += T
            else:
                h[sl_i, sl_j] += phase * T
                h[sl_j, sl_i] += phase * T.conj().T
    if np.allclose(h.imag, 0):
        h = h.real
    return h


def ff_ground_correlation(h, mu=0.0, tol=1e-10, return_energy=False):
    """C_ij = <c_i^dag c_j> for the Fermi sea of all single-particle levels with eps < mu.
    Warns if a level lies within tol of mu (degenerate ground state)."""
    eps, V = np.linalg.eigh(h)
    if np.any(np.abs(eps - mu) < tol):
        warnings.warn("single-particle level at the Fermi energy: ground state degenerate")
    occ = eps < mu
    Vo = V[:, occ]
    C = (Vo.conj() @ Vo.T)
    if return_energy:
        return C, float(np.sum(eps[occ] - mu))
    return C


def _h_binary(nu):
    nu = np.clip(nu, 1e-15, 1 - 1e-15)
    return float(-np.sum(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)))


def ff_entropy(C, modes):
    nu = np.linalg.eigvalsh(C[np.ix_(modes, modes)])
    return _h_binary(nu)


def ff_profile(C, norb, cuts):
    """S(x) for the block of the first x unit cells (x in cuts)."""
    return np.array([ff_entropy(C, np.arange(x * norb)) for x in cuts])


def ff_infinite_block(intervals, ell):
    """Exact entropy of ell consecutive sites of an infinite one-band chain whose Fermi sea is the union
    of k-intervals [(a1,b1), ...] in (-pi, pi].  C(r) = sum (e^{i b r} - e^{i a r}) / (2 pi i r)."""
    r = np.arange(-(ell - 1), ell)
    c = np.zeros(len(r), complex)
    for a, b in intervals:
        with np.errstate(divide="ignore", invalid="ignore"):
            cr = (np.exp(1j * b * r) - np.exp(1j * a * r)) / (2j * np.pi * r)
        cr[r == 0] = (b - a) / (2 * np.pi)
        c += cr
    from scipy.linalg import toeplitz
    C = toeplitz(c[ell - 1:], c[ell - 1::-1])
    return _h_binary(np.linalg.eigvalsh(C))


def poly_band_blocks(kF, scale=1.0):
    """Hopping blocks for eps(k) = scale * prod_j (cos k - cos k_j): a one-band model whose Fermi sea at
    mu=0 has exactly F = len(kF) Fermi pairs at +-k_j (hopping range F).  Velocities
    v_j = scale * sin k_j * prod_{i != j} |cos k_j - cos k_i|.  Returns (blocks, velocities)."""
    kF = np.asarray(kF, float)
    # polynomial in u = cos k
    poly = np.poly1d([1.0])
    for k in kF:
        poly = poly * np.poly1d([1.0, -np.cos(k)])
    # cos^n k -> Chebyshev: cos(m k) coefficients via numpy chebyshev conversion
    from numpy.polynomial import chebyshev as Ch
    cheb = Ch.poly2cheb(poly.coeffs[::-1])          # eps = sum_m a_m T_m(u) = sum_m a_m cos(m k)
    blocks = {0: scale * cheb[0]}
    for m in range(1, len(cheb)):
        blocks[m] = scale * cheb[m] / 2.0          # cos(mk) = (e^{imk}+e^{-imk})/2
    v = []
    for j, k in enumerate(kF):
        pr = np.prod([abs(np.cos(k) - np.cos(kk)) for i, kk in enumerate(kF) if i != j])
        v.append(scale * np.sin(k) * pr)
    return blocks, np.array(v)


def ff_ring_correlation(occ_k, L):
    """Toeplitz correlation matrix of a one-band ring from the boolean occupation of k = 2 pi n / L (+shift).
    occ_k: array of the occupied momenta.  C_ij = (1/L) sum_k e^{-ik(i-j)}; entropies only need eigvals."""
    from scipy.linalg import toeplitz
    r = np.arange(L)
    c = np.exp(1j * np.outer(r, np.asarray(occ_k))).sum(axis=1) / L
    return toeplitz(c.conj(), c)


def ff_ring_block_entropies(occ_k, L, xs):
    C = ff_ring_correlation(occ_k, L)
    return np.array([_h_binary(np.linalg.eigvalsh(C[:x, :x])) for x in xs])


def ff_ring_energy(blocks, L, bc="periodic", mu=0.0):
    """Ground energy of a one-orbital translation-invariant chain on a ring via its dispersion."""
    shift = 0.0 if bc == "periodic" else np.pi / L
    k = 2 * np.pi * np.arange(L) / L + shift
    eps = np.zeros(L)
    for r, T in blocks.items():
        t = complex(np.asarray(T).ravel()[0])
        eps += (t.real if r == 0 else 2 * (t * np.exp(1j * k * r)).real)
    return float(np.sum(np.minimum(eps - mu, 0.0))), eps
