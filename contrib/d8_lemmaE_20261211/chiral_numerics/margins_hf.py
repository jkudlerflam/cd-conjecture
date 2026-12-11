"""[numerical] Margins of the n=2 COEFFICIENT member and their fate under Hartree-Fock shifts, as a function of t.

Schemes (all one-body symbols in band units t^12|T00|; couplings per t^2 or t^4):
  A  first-order HF, mu = 0 (bare u fixed; G from the free sea)
  B  first-order HF, mu tuned so the filling equals the free filling (the single physical control mu ~ u)
  C  self-consistent HF, filling fixed (mu re-tuned every iteration)
  D  C + Fock self-energy of the induced interaction V_ind (chi00.json), O(t^4)  [heuristic: static
     approximation of the 2nd-order self-energy, valid because orbital-0 scales >> narrow band]
For every t and scheme: number of Fermi points, k_a, max|dk_a|, the pair-sum mismatch Delta_ps(t)
=|k0+k3-k1-k2| (mod 2pi), the k<->pi-k (2k_L-2k_R) mismatches, nearest separation, and the ratio of the
mismatch change to Delta_ps(0) = 1.92e-4. Writes margins_hf.json. Full scan ~18 min on one core
(1.5-2.5 min per t); pass a comma-separated t list to split it into runs < 10 min.
"""
import json, sys, time
import numpy as np
from scipy.optimize import brentq
from common import M, HERE, crossings, filling, mismatches, corr_fft, wrap

T0 = time.time()
NK = 2 ** 20
chi = json.load(open(HERE / "chi00.json"))
Vr = dict(zip(chi["r"], chi["Vind_r_per_t4"]))
RMAX = max(chi["r"])

free_fill, free_pts = filling(M.h_free)
k_free = np.array([p["k"] for p in free_pts])
mis_free = mismatches(k_free)
D0 = mis_free[0][0]


def onebody(tt, Gf, extra=None):
    def h(k, Gf=Gf):
        out = M.h_free(k) + tt ** 2 * (M.h4_onebody_symbol(k) + M.hf_symbol(k, Gf))
        if extra is not None:
            out = out + extra(k)
        return out
    return h


def induced_fock(tt, Gf):
    """Sigma_11(k) = -sum_r V_ind(r) G_11(r) e^{-ikr}, V_ind = t^4 Vr."""
    rs = np.arange(-RMAX, RMAX + 1)
    g11 = np.array([Gf(int(r))[1, 1] for r in rs])
    coef = -tt ** 4 * np.array([Vr[int(r)] for r in rs]) * g11

    def S(k):
        k = np.asarray(k)
        val = np.exp(-1j * np.multiply.outer(k, rs)) @ coef
        out = np.zeros(k.shape + (2, 2), complex)
        out[..., 1, 1] = val
        return out
    # tabulate on a fine grid + interpolate would be faster; direct sum is fine for root finding on 2e5 grid in chunks
    return S


def tune_mu(h, target, mu0=0.0):
    f = lambda mu: filling(h, mu, ngrid=100001)[0] - target
    a, b = mu0 - 2e-5, mu0 + 2e-5
    fa, fb = f(a), f(b)
    while fa > 0:
        a -= 4e-5; fa = f(a)
    while fb < 0:
        b += 4e-5; fb = f(b)
    return brentq(f, a, b, xtol=1e-15)


def record(h, mu, label, tt):
    pts = crossings(h, mu)
    k = np.array([p["k"] for p in pts])
    rec = dict(t=tt, scheme=label, mu=mu, nF=len(k), k=k.tolist(), v=[p["v"] for p in pts])
    if len(k) == 4:
        mm = mismatches(k)
        dps = abs(float(wrap(k[0] + k[3] - k[1] - k[2])))
        rec.update(max_abs_dk=float(np.abs(k - k_free).max()), Delta_ps=dps,
                   dDelta_ps_over_Delta0=(dps - D0) / D0,
                   kpik=[abs(float(wrap(2 * k[0] - 2 * k[2]))), abs(float(wrap(k[0] + k[1] - k[2] - k[3]))),
                         abs(float(wrap(2 * k[1] - 2 * k[3])))],
                   smallest_nonforward=[[q, list(a), list(b)] for q, a, b in mm[:4]],
                   min_sep=float(min(abs(wrap(k[i] - k[j])) for i in range(4) for j in range(i + 1, 4))))
    return rec


ts = [3e-6, 1e-5, 2e-5, 3e-5, 5e-5, 8e-5, 1e-4, 1.5e-4, 2e-4]
OUT = "margins_hf.json"
if len(sys.argv) > 1:  # split the scan (each t takes 1.5-2.5 min): python3 margins_hf.py 8e-5,1e-4
    ts = [float(z) for z in sys.argv[1].split(",")]
    OUT = "margins_hf_%s.json" % sys.argv[1].replace(",", "_")
G0f, _, _ = corr_fft(M.h_free, 0.0, NK)
res = []
for tt in ts:
    hA = onebody(tt, G0f)
    res.append(record(hA, 0.0, "A_firstorder_mu0", tt))
    muB = tune_mu(hA, free_fill)
    res.append(record(hA, muB, "B_firstorder_fixedfill", tt))
    # C: self-consistent, fixed filling
    Gf, mu = G0f, muB
    for it in range(200):
        h = onebody(tt, Gf)
        mu = tune_mu(h, free_fill, mu)
        Gn, _, _ = corr_fft(h, mu, NK)
        diff = max(np.abs(Gn(d) - Gf(d)).max() for d in (-1, 0, 1))
        mixed = {d: 0.5 * Gf(d) + 0.5 * Gn(d) for d in (-1, 0, 1)}
        Gf = lambda d, mixed=mixed: mixed[d]
        if diff < 1e-11:
            break
    hC = onebody(tt, Gn)
    rC = record(hC, mu, "C_selfconsistent_fixedfill", tt)
    rC["iters"] = it + 1
    rC["converged"] = bool(diff < 1e-11)
    res.append(rC)
    # D: add induced Fock (built from the self-consistent G)
    S = induced_fock(tt, Gn)
    hD = onebody(tt, Gn, extra=S)
    muD = tune_mu(hD, free_fill, mu)
    rD = record(hD, muD, "D_C_plus_induced_fock", tt)
    res.append(rD)
    for r in res[-4:]:
        print("%.2g %-28s nF=%d maxdk=%s Dps=%s rel=%s" % (tt, r["scheme"], r["nF"], r.get("max_abs_dk"),
              r.get("Delta_ps"), r.get("dDelta_ps_over_Delta0")), flush=True)
    print("   t=%.2g done %.0fs" % (tt, time.time() - T0), flush=True)

out = dict(status="[numerical] HF margins scan, NK=2^20 for correlations, root-refined Fermi points",
           free=dict(filling=free_fill, k=k_free.tolist(), v=[p["v"] for p in free_pts],
                     weight_orb1=[float(abs(p["vec"][1]) ** 2) for p in free_pts],
                     smallest_nonforward=[[q, list(a), list(b)] for q, a, b in mis_free[:8]], Delta_ps0=D0),
           scan=res, runtime_s=time.time() - T0)
json.dump(out, open(HERE / OUT, "w"), indent=1)
