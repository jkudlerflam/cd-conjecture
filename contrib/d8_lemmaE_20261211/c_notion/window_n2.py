"""[numerical] Size of the RG-free thermal window (Lemma W of README.md) for the n = 2
logical model of contrib/d8_rg_matching_20261211/numerics (model_n2.json).

Units: energies in t^12 |T00| ("band units"), lengths in cells.
Splitting H_code = H_0 + W with
  H_0 = bare band + t^2 * (one-body part of H4) + t^2 * Q   (quadratic)
  W   = t^2 * (two-body part of H4 - Q)                       (one bond per cell)
Q is a one-body bond operator chosen to minimise the eigenvalue spread of W's bond term.
Only the known order-t^14 interaction is included; the uncomputed t^15 terms are NOT.

Outputs (window_n2.json):
  spread of the two-body bond term before/after the optimal one-body subtraction (per t^2),
  Fermi points and velocities of the bare band, B0 = sum 1/|v_a|, A0 = sum |v_a|,
  exact free (f_0 - e_0)(T) vs the Sommerfeld term -(pi/12) T^2 B0,
  and the largest t for which a window with 10% total relative error exists.
Runtime: ~1 min on one core.
"""
import json, sys, itertools
from pathlib import Path
import numpy as np
from scipy.optimize import brentq, minimize

HERE = Path(__file__).resolve().parent
NUM = HERE.parents[1] / "d8_rg_matching_20261211" / "numerics"
D = json.loads((NUM / "model_n2.json").read_text())
T = np.array(D["T_over_absT00"]); U = D["u_over_absT00"]; CHI = D["chi_over_u"] * U

# ---- fermionic operators on the 4 bond modes (JW, order as in model.py: 0,1 = cell x; 2,3 = cell x+1)
nm = 4
I2 = np.eye(2); Zp = np.diag([1., -1.]); a = np.array([[0., 1.], [0., 0.]])  # a|1>=|0>
def kron(*m):
    out = np.eye(1)
    for x in m: out = np.kron(out, x)
    return out
C = [kron(*([Zp] * j + [a] + [I2] * (nm - j - 1))) for j in range(nm)]
Cd = [c.T.conj() for c in C]

two = np.zeros((16, 16)); one = np.zeros((16, 16), complex)
for S, Sp, c in D["H4_normal_ordered_over_absT00"]:
    if len(S) == 2:
        two = two + c * Cd[S[0]] @ Cd[S[1]] @ C[Sp[1]] @ C[Sp[0]]
    elif len(S) == 1:
        one = one + c * Cd[S[0]] @ C[Sp[0]]
assert np.allclose(two, two.T.conj())
spread = lambda M: float(np.ptp(np.linalg.eigvalsh((M + M.T.conj()) / 2)))
sp_raw = spread(two)

def Qop(p):
    # real symmetric one-body bond term (H4 is real)
    h = np.zeros((nm, nm))
    h[np.triu_indices(nm)] = p
    h = h + np.triu(h, 1).T
    return sum(h[i, j] * Cd[i] @ C[j] for i in range(nm) for j in range(nm))
nprm = len(np.triu_indices(nm)[0])
# good start: Q = sum_i (1/2) sum_j g_ij n_i, g_ij the density-density coefficients of the two-body part
g = np.zeros((nm, nm))
# exact and exact: read g_ij from the diagonal of `two` on two-particle basis states
diag = np.real(np.diag(two))
occ = [[(s >> (nm - 1 - m)) & 1 for m in range(nm)] for s in range(16)]
for i in range(nm):
    for j in range(nm):
        if i != j:
            st = [s for s in range(16) if occ[s][i] and occ[s][j] and sum(occ[s]) == 2][0]
            g[i, j] = diag[st]
start = np.zeros((nm, nm)); np.fill_diagonal(start, 0.5 * g.sum(1))
best = None
for seed in range(6):
    rng = np.random.default_rng(seed)
    x0 = start[np.triu_indices(nm)] * (1 + (0 if seed == 0 else 0.1 * rng.normal(size=nprm)))
    r = minimize(lambda p: spread(two - Qop(p)), x0, method="Powell",
                 options=dict(maxiter=200000, xtol=1e-8, ftol=1e-12))
    if best is None or r.fun < best.fun: best = r
best_h = np.zeros((nm, nm)); best_h[np.triu_indices(nm)] = best.x; best_h = best_h + np.triu(best_h, 1).T
Q = Qop(best.x); sp_opt = spread(two - Q)

# ---- bare band, Fermi points
J2 = np.array([[0, 1], [-1, 0]])
def h0(k):
    k = np.asarray(k)[..., None, None]
    return np.exp(1j * k) * T + np.exp(-1j * k) * T.T + U * np.eye(2) + 1j * CHI * J2
ks = np.linspace(-np.pi, np.pi, 400001)
E = np.linalg.eigvalsh(h0(ks))
pts = []
for b in range(2):
    f = lambda k: np.linalg.eigvalsh(h0(np.array([k])))[0, b]
    s = np.sign(E[:, b])
    for i in np.where(s[1:] != s[:-1])[0]:
        k = brentq(f, ks[i], ks[i + 1], xtol=1e-15); hh = 1e-7
        pts.append((k, b, (f(k + hh) - f(k - hh)) / (2 * hh)))
v = np.array([p[2] for p in pts]); B0 = float(np.sum(1 / abs(v))); A0 = float(np.sum(abs(v)))
# distance of band extrema / other features from mu = 0
ext = [float(min(abs(E[:, b]).min(), 1)) for b in range(2)]
band_ranges = [[float(E[:, b].min()), float(E[:, b].max())] for b in range(2)]

# ---- exact free thermal term (infinite volume, mu = 0): f0 - e0 = -T int dk/2pi sum_b log(1+e^{-|e|/T})
kk = np.linspace(-np.pi, np.pi, 4_000_001)[:-1]
Ek = np.linalg.eigvalsh(h0(kk))
def free_thermal(Tm):
    return float(-Tm * np.mean(np.sum(np.log1p(np.exp(-abs(Ek) / Tm)), axis=1)))
thetas = np.logspace(-9, -4, 41)
rows = []
for th in thetas:
    ex = free_thermal(th); som = -(np.pi / 12) * th ** 2 * B0
    rows.append(dict(T=th, exact=ex, sommerfeld=som, rel_dev=abs(ex / som - 1)))

# ---- window: need |rel_dev| <= 0.05 and delta_W <= 0.05*(pi/12) T^2 B0, delta_W = t^2 * sp_opt
# (two-sided Lemma W uses the eigenvalue spread of the per-cell W; factor 1 suffices, see README)
# largest grid T such that every grid T' <= T has rel_dev <= 5% (contiguous from below)
Tmax = None
for r in rows:
    if r["rel_dev"] > 0.05: break
    Tmax = r["T"]
tmax = float(np.sqrt(0.05 * (np.pi / 12) * Tmax ** 2 * B0 / sp_opt)) if Tmax else None
# ---- consistency check at t = tmax: full quadratic H_0 = bare + t^2 (one-body part of H4 + Q)
MODE = {0: (0, 0), 1: (0, 1), 2: (1, 0), 3: (1, 1)}
hq = np.zeros((nm, nm))
for S, Sp, c in D["H4_normal_ordered_over_absT00"]:
    if len(S) == 1: hq[S[0], Sp[0]] += c
hq = hq + best_h  # Q's single-particle matrix
def hfull(k, t):
    k = np.asarray(k); out = h0(k).astype(complex)
    for i in range(nm):
        for j in range(nm):
            (di, oi), (dj, oj) = MODE[i], MODE[j]
            out[..., oi, oj] += t ** 2 * hq[i, j] * np.exp(1j * k * (dj - di))
    return out
chk = None
if tmax:
    Ef = np.linalg.eigvalsh(hfull(kk, tmax))
    # Fermi velocities of H_0(tmax) from sign changes on the fine grid
    vs = []
    for b in range(2):
        s_ = np.sign(Ef[:, b]); idx = np.where(s_[1:] != s_[:-1])[0]
        for i in idx:
            vs.append((Ef[i + 1, b] - Ef[i, b]) / (kk[1] - kk[0]))
    Bt = float(np.sum(1 / np.abs(vs)))
    devs = []
    for th in [Tmax / 10, Tmax / 3, Tmax]:
        ex = float(-th * np.mean(np.sum(np.log1p(np.exp(-abs(Ef) / th)), axis=1)))
        devs.append(dict(T=th, rel_dev_vs_own_B=abs(ex / (-(np.pi / 12) * th ** 2 * Bt) - 1),
                         rel_dev_vs_bare_B0=abs(ex / (-(np.pi / 12) * th ** 2 * B0) - 1)))
    chk = dict(t=tmax, n_fermi_points=len(vs), B_of_H0=Bt, B_rel_change=Bt / B0 - 1, thermal=devs)
out = dict(
    check_full_quadratic_H0_at_tmax=chk,
    units="band units t^12|T00|, |T00|=%.4e (t^12 physical units); lengths in cells" % D["abs_T00_physical_units_of_t12"],
    twobody_bond_spread_per_t2_raw=sp_raw,
    twobody_bond_spread_per_t2_after_onebody_subtraction=sp_opt,
    fermi_points=[dict(k=p[0], band=p[1], v=p[2]) for p in pts],
    B0_sum_inv_v=B0, A0_sum_v=A0, vmin_over_vmax=float(abs(v).min() / abs(v).max()),
    band_ranges=band_ranges,
    free_thermal_vs_sommerfeld=rows,
    T_max_sommerfeld_5pct=Tmax,
    t_max_for_window_5pct_plus_5pct=tmax,
    caveat="only the order-t^14 interaction is included; t^15 payload-dependent terms were never computed",
)
json.dump(out, open(HERE / "window_n2.json", "w"), indent=1)
print(json.dumps({k: out[k] for k in out if k != "free_thermal_vs_sommerfeld"}, indent=1))
