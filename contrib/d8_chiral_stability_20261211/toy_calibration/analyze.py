"""Analyse iDMRG data: FES central charge (cfit.c_fes on bond-averaged S vs xi_chi) and the single-particle
correlation length xi_1 (charge-1 sector of the transfer matrix). Locked relative mode (Cooper channel gapped)
<=> xi_1 stays finite while xi_chi -> infinity. Extrapolation 1/xi_1 = a + b/xi_chi over the 3 largest chi;
xi_1(inf) = 1/a. xi_chi = max(xi_0, xi_2) (charge-0 and charge-2 sectors).  Writes data/summary.json."""
import json, glob, sys
import numpy as np
sys.path.insert(0, "/home/user/cd-conjecture/contrib/c_numerics_20261211/pipeline")
import cfit as cf
from band import fermi, mismatch

rows = []
for fn in sorted(glob.glob("data/idmrg_*.json")):
    d = json.load(open(fn))
    if d.get("skipped"):
        continue
    R = d["runs"]
    chi = np.array([r["chi"] for r in R]); S = np.array([r["Smean"] for r in R])
    x0 = np.array([r["xi"] for r in R]); x1 = np.array([r["xi1"] for r in R]); x2 = np.array([r["xi2"] for r in R])
    xc = np.maximum(np.where(x0 < 1e4, x0, 0), x2)
    c = cf.c_fes(S, xc, drop=(0, 1))
    A = np.c_[np.ones(3), 1 / xc[-3:]]
    a, b = np.linalg.lstsq(A, 1 / x1[-3:], rcond=None)[0]
    ks, v, _ = fermi(d["phi"], 0.25)
    rat = x1 / xc
    locked = bool(a > 0 and rat[-1] < 0.6 * rat[0] and 1 / a < xc[-1])
    rows.append(dict(phi=d["phi"], q=abs(mismatch(ks)), V=d["V"], chi=chi.tolist(), S=S.tolist(), xi0=x0.tolist(),
                     xi1=x1.tolist(), xi2=x2.tolist(), xi_chi=xc.tolist(), c_fes=c.value, c_stat=c.stat, c_sys=c.sys,
                     inv_xi1_inf=float(a), xi1_inf=float(1 / a) if a > 0 else None, ratio=rat.tolist(), locked=locked))
    print(f"phi={d['phi']:.3f} q={rows[-1]['q']:.3f} V={d['V']:+.2f} chi<={chi[-1]} c_fes={c.value:.2f}±{c.stat:.2f}±{c.sys:.2f} "
          f"xi_chi={xc[-1]:.1f} xi1={x1[-1]:.1f} xi1/xi_chi: {np.round(rat,2).tolist()} xi1(inf)={(1/a if a>0 else np.inf):.1f} -> {'LOCKED' if locked else 'gapless'}")
json.dump(rows, open("data/summary.json", "w"), indent=1)
