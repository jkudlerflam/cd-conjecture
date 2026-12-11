"""Shared helpers for chiral_numerics/ (n=2 COEFFICIENT member, band units t^12|T00|).

Model (unchanged from d8_rg_matching_20261211/numerics/model.py, i.e. vertices/model_coef_n2.json):
  H/(t^12|T00|) = sum_x [c_x^dag T c_{x+1} + h.c.] + u N + i chi sum_x (c_{x0}^dag c_{x1} - h.c.) + t^2 sum_x H4(x,x+1)
Nothing here is new physics input; all coefficients come from the repo.
"""
import sys, json, itertools
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
CONTRIB = HERE.parents[1]
sys.path.insert(0, str(CONTRIB / "d8_rg_matching_20261211" / "numerics"))
sys.path.insert(0, str(CONTRIB / "d8_fragility_20261211" / "rg"))
import model as M  # noqa: E402

TWOPI = 2 * np.pi
wrap = lambda x: (np.asarray(x) + np.pi) % TWOPI - np.pi

# the giant right-cell term: a n_R0 + b n_R1 + c n_R0 n_R1 (per t^2, band units)
PAR = {}
for c, (dp, i), (dq, j) in M.ONEBODY:
    if dp == dq == 1 and i == j:
        PAR["a" if i == 0 else "b"] = c
for W, p, q, r, s in M.TWOBODY:
    if {p, q} == {(1, 0), (1, 1)}:
        PAR["c"] = W  # coefficient of c^dag_R0 c^dag_R1 c_R1 c_R0 = n_R0 n_R1
G_PAR = PAR["c"]  # = -2W, W = 4.57e5


def bands(hsym, ks):
    return np.linalg.eigh(hsym(ks))


def crossings(hsym, mu=0.0, ngrid=200001):
    """All (k, band, v, vec) with e_band(k) = mu, sorted by k."""
    ks = np.linspace(-np.pi, np.pi, ngrid)
    e = np.linalg.eigvalsh(hsym(ks))
    pts = []
    for b in range(2):
        f = lambda k, b=b: np.linalg.eigvalsh(hsym(np.array([k])))[0, b] - mu
        s = np.sign(e[:, b] - mu)
        for i in np.where(s[1:] != s[:-1])[0]:
            k = brentq(f, ks[i], ks[i + 1], xtol=1e-16, rtol=1e-15)
            h = 1e-7
            v = (f(k + h) - f(k - h)) / (2 * h)
            w, vec = np.linalg.eigh(hsym(np.array([k])))
            pts.append(dict(k=float(k), band=b, v=float(v), vec=vec[0][:, b]))
    pts.sort(key=lambda p: p["k"])
    return pts


def filling(hsym, mu=0.0, ngrid=200001):
    """Exact (root-refined) occupied measure / 2pi, summed over the two bands."""
    pts = crossings(hsym, mu, ngrid)
    tot = 0.0
    for b in range(2):
        kb = [p["k"] for p in pts if p["band"] == b]
        knots = [-np.pi] + kb + [np.pi]
        for lo, hi in zip(knots[:-1], knots[1:]):
            mid = 0.5 * (lo + hi)
            if np.linalg.eigvalsh(hsym(np.array([mid])))[0, b] < mu:
                tot += hi - lo
    return tot / TWOPI, pts


def mismatches(k):
    """All non-forward quartic mismatches |k_a+k_b-k_c-k_d| (mod 2pi) for unordered pairs {a,b}!={c,d}."""
    k = np.asarray(k)
    P = len(k)
    prs = list(itertools.combinations_with_replacement(range(P), 2))
    out = []
    for p1, p2 in itertools.combinations(prs, 2):
        q = abs(float(wrap(k[list(p1)].sum() - k[list(p2)].sum())))
        out.append((q, p1, p2))
    out.sort()
    return out


def corr_fft(hsym, mu=0.0, nk=2 ** 20):
    """G(r)[i,j] = <c^dag_{x,i} c_{x+r,j}> for all r (FFT), and the filling on the grid."""
    ks = TWOPI * (np.arange(nk) + 0.5) / nk - np.pi
    e, v = np.linalg.eigh(hsym(ks))
    occ = (e < mu).astype(float)
    P = np.einsum("kin,kn,kjn->kij", v, occ, v.conj())  # P_ij = <c^dag_kj c_ki>
    # G(r)_{ij} = mean_k e^{ikr} P_ji(k)
    G = {}
    for i in range(2):
        for j in range(2):
            # ifft gives (1/nk) sum_m P_m e^{+2pi i m r/nk}; k = k0 + 2pi m/nk, so multiply by e^{i k0 r} (signed r)
            G[i, j] = np.fft.ifft(P[:, j, i])
    k0 = ks[0]
    def Gfun(d):
        return np.exp(1j * k0 * d) * np.array([[G[i, j][d % nk] for j in range(2)] for i in range(2)])
    return Gfun, occ.sum() / nk, G
