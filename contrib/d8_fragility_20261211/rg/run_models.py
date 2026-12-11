"""[heuristic RG] Actual t^14 interactions (vertices/model_*.json) at the members' Fermi points.
Couplings per t^2; energies |T00| band units. Writes models.json."""
import json, sys
import numpy as np
from apply import load_fermi, model_terms, summary
from fragility import FermiSet

V = "../vertices/"
cases = [] if len(sys.argv) > 1 else [("coef_n2", "fermi_model_coef_n2.json", V + "model_coef_n2.json"),
         ("wall_n2", "fermi_model_wall_n2.json", V + "model_wall_n2.json"),
         ("wall_n3", "fermi_model_wall_n3.json", V + "model_wall_n3.json")]
extra = sys.argv[1:]
for a in extra:
    nm, f, m = a.split(",")
    cases.append((nm, f, m))
out = {}
for name, ff, mf in cases:
    fs, fd = load_fermi(ff)
    two, three, md = model_terms(mf)
    G = fs.gamma_from_twobody(two)
    G = np.where(fs.mis < fs.Lambda, G, 0.0)  # keep only (near-)resonant entries
    s = summary(fs, G)
    # flow: per t^2 scale C = max dimensionless vertex; scan t
    C = s["vertex_dimless_max"]
    sw = fs.switch[fs.switch > 0]
    l_last = float(sw.max()) if len(sw) else 0.0
    exact_nonfwd = [p for p in s["processes"] if p["mismatch"] == 0.0]
    res = dict(member=name, k=fs.k.tolist(), v=fs.v.tolist(), Lambda=fs.Lambda, n_three_body=len(three),
               C_dimless_per_t2=C, forward_dimless_max_per_t2=s["forward_dimless_max"],
               exact_nonforward=len(exact_nonfwd), last_switch_off_l=l_last,
               processes=sorted(s["processes"], key=lambda p: p["mismatch"])[:40])
    # unit-direction flow: homogeneous if all mismatches are 0 or switched off; run at several t
    scans = []
    for t in np.logspace(np.log10(0.3 / np.sqrt(C)), np.log10(1e-4 / np.sqrt(C)), 8):
        lam = t * t
        r = fs.flow(lam * G, lmax=l_last + 2000.0 / (lam * C) if exact_nonfwd else l_last + 1.0, threshold=1.0)
        top = np.unravel_index(np.argmax(np.abs(fs.dimless(r["G"]) * fs.mask_at(r["l_end"]))), G.shape)
        scans.append(dict(t=t, lam_C=lam * C, reason=r["reason"], l_end=r["l_end"], s_end=r["l_end"] * lam * C,
                          top="".join(fs.label(i) for i in top[:2]) + "<-" + "".join(fs.label(i) for i in top[2:])))
        print(name, "t=%.3e" % t, "lamC=%.3g" % (lam * C), r["reason"], "l=%.4g" % r["l_end"], "s=%.4g" % (r["l_end"] * lam * C), scans[-1]["top"], flush=True)
    res["scan"] = scans
    if not exact_nonfwd:
        res["t_c"] = float(np.sqrt(fs.critical_scale(G, l_last + 1.0, 1.0, lo=1e-3 / C, hi=1e3 / C)))
        print(name, "t_c (no coupling reaches 1 before all near-resonant terms switch off) = %.3e" % res["t_c"])
    out[name] = res
    print(name, "C=%.4g fwd=%.4g" % (C, s["forward_dimless_max"]), "exact nonfwd", len(exact_nonfwd), "Lambda", fs.Lambda, "l_last", l_last)
    for p in res["processes"][:12]:
        print("   ", p["chiral"], "q=%.3g" % p["mismatch"], "amp~=%.4g" % p["amp_dimless_per_unit"], "dDelta/unit=%.4g" % p["dim_shift_per_unit"])
json.dump(out, open("models.json" if not extra else "models_" + "_".join(a.split(",")[0] for a in extra) + ".json", "w"), indent=1, default=float)
