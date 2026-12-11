"""Attack (b), noise-aware version.  Floating-point ED cannot resolve ||e^{sH}Ae^{-sH}|| directly
once e^{s*omega_max}*1e-16 exceeds the true value (free XX then shows spurious slopes 14-17 instead of
<= 4).  We therefore measure the energy-transfer profile
   a(omega) = max{ |<m|A|n>| : |E_m - E_n| in [omega, omega+0.5) },  A = n_j - 1/2 (centre),
down to a 1e-12 floor, and the growth G_c(s) = || A_c * e^{s W} || with entries below the floor removed
(a noise-free lower estimate of the true growth).  Open chains, half filling.
Models: XX (free), XXZ Delta=1 (integrable), XXZ Delta=.5 + NNN J2=.5 (non-integrable).
Claude Opus 5.5 adversary subagent, 2026-12-11."""
import numpy as np, json, sys
from scipy.linalg import eigh
from scipy.sparse.linalg import svds
sys.path.insert(0, '.')
from imag_time_growth import ham, nop
FLOOR = 1e-12
svals = np.array([0, 1, 2, 3, 4, 5, 6, 8])
out = {"floor": FLOOR, "svals": svals.tolist()}
for name, (D, J2) in {"XX": (0, 0), "XXZ1": (1, 0), "XXZ_NNN": (.5, .5)}.items():
    for L in (10, 12, 14):
        N = L // 2
        H, B = ham(L, N, D, J2); E, V = eigh(H); A = V.T @ nop(B, L // 2) @ V
        W = E[:, None] - E[None, :]
        absA = np.abs(A); Aw = np.abs(W)
        bins = np.arange(0, Aw.max() + 0.5, 0.5)
        prof = []
        for a in bins:
            m = (Aw >= a) & (Aw < a + 0.5)
            prof.append(float(absA[m].max()) if m.any() else 0.0)
        Ac = np.where(absA > FLOOR, A, 0.0)
        G = []
        for s in svals:
            M = Ac * np.exp(s * W)
            G.append(float(svds(M, k=1, return_singular_vectors=False, tol=1e-8)[0]))
        lg = np.log(G); slope = (np.diff(lg) / np.diff(svals)).tolist()
        omax = float(bins[max(i for i, p in enumerate(prof) if p > FLOOR)])
        out[f"{name}_L{L}"] = dict(profile_bins=bins.tolist(), profile=prof, logG=lg.tolist(), slope=slope,
                                    omega_max_above_floor=omax)
        print(name, L, "omega_max(>1e-12)=%.1f" % omax, "| log10 a(omega) at omega=0,2,4,6,8,10,12:",
              " ".join("%.1f" % np.log10(max(prof[int(2 * w)], 1e-300)) if 2 * w < len(prof) else "-" for w in (0, 2, 4, 6, 8, 10, 12)),
              "| slope:", " ".join(f"{x:.2f}" for x in slope), flush=True)
json.dump(out, open("imag_time_profile.json", "w"), indent=1)
