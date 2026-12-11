"""Branch comparison with directly evaluated energies (data/direct_*.json from direct.py) [numerical].
Each state is labelled locked (xi_1/xi_chi < 0.6) or unlocked, xi_chi = max(xi_0, xi_2). Per branch, the lowest
direct energy (E_mpo, cross-checked against E_terms) per chi is kept and extrapolated E = E_inf + a/xi_chi^2 over the
last 3 chi (same ansatz as compare.py). Also reports the spread: E_inf from the last 2 chi, and max |E_dmrg - E_mpo|.
Only stationary states (|E_dmrg - E_mpo| < 1e-7) enter the branches; non-stationary ones are listed with
label "(nonconv)" and their direct E (a variational upper bound) is reported as min_E_nonconverged.
Writes data/compare_direct.json."""
import json, glob
import numpy as np
from band import fermi, mismatch

pts = {}
dev = {}
for fn in sorted(glob.glob("data/direct_*.json")):
    d = json.load(open(fn))
    k = (round(d["phi"], 3), round(d["V"], 2))
    for r in d["runs"]:
        xc = max(r["xi0"] if r["xi0"] < 1e4 else 0, r["xi2"])
        lab = "locked" if r["xi1"] / xc < 0.6 else "unlocked"
        assert abs(r["E_mpo"] - r["E_terms"]) < 1e-9, (fn, r)
        dev[k] = max(dev.get(k, 0), abs(r["E_dmrg"] - r["E_mpo"]))
        conv = abs(r["E_dmrg"] - r["E_mpo"]) < 1e-7   # stationary iDMRG point
        pts.setdefault(k, []).append(dict(chi=r["chi"], E=r["E_mpo"], xc=xc, xi1=r["xi1"], lab=lab if conv else lab + "(nonconv)",
                                          seed=d["V0"], nerr=r["norm_err_before"]))


def einf(S):
    best = {}
    for s in S:
        if s["chi"] not in best or s["E"] < best[s["chi"]]["E"]:
            best[s["chi"]] = s
    S = [best[c] for c in sorted(best)]
    if not S:
        return None, None, None
    if len(S) == 1:
        return None, [S[0]["chi"]], S[0]["E"]
    fits = []
    for SS in (S[-3:], S[-2:]):
        A = np.c_[np.ones(len(SS)), [s["xc"] ** -2 for s in SS]]
        fits.append(float(np.linalg.lstsq(A, [s["E"] for s in SS], rcond=None)[0][0]))
    return fits, [s["chi"] for s in S[-3:]], S[-1]["E"]


out = []
for (phi, V), st in sorted(pts.items(), key=lambda x: (x[0][1], x[0][0])):
    q = abs(mismatch(fermi(phi, 0.25)[0]))
    row = dict(phi=phi, q=q, V=V, max_dE_dmrg_vs_direct=dev[(phi, V)],
               states=[(s["chi"], s["seed"], s["lab"], round(s["E"], 9), round(s["xi1"], 1), round(s["xc"], 1)) for s in st])
    for lab in ("locked", "unlocked"):
        f, c, elast = einf([s for s in st if s["lab"] == lab])
        row[lab] = dict(E_inf3=f[0] if f else None, E_inf2=f[1] if f else None, chis=c, E_last=elast)
    L, U = row["locked"], row["unlocked"]
    if L["E_inf3"] is not None and U["E_inf3"] is not None:
        row["dE3"] = L["E_inf3"] - U["E_inf3"]; row["dE2"] = L["E_inf2"] - U["E_inf2"]
        row["dE_lastchi"] = L["E_last"] - U["E_last"] if L["chis"][-1] == U["chis"][-1] else None
        row["gs"] = "locked" if row["dE3"] < 0 else "unlocked"
    else:
        labs = {s["lab"] for s in st if "nonconv" not in s["lab"]}
        row["gs"] = (labs.pop() + "* (only stationary branch)") if len(labs) == 1 else "no stationary state"
    nc = [s["E"] for s in st if "nonconv" in s["lab"]]
    row["min_E_nonconverged"] = min(nc) if nc else None
    cv = [s["E"] for s in st if "nonconv" not in s["lab"]]
    row["min_E_converged"] = min(cv) if cv else None
    out.append(row)
    print(f"V={V:+.2f} q={q:.3f} gs={row['gs']} dE3={row.get('dE3')} dE2={row.get('dE2')} "
          f"dE_lastchi={row.get('dE_lastchi')} |E_dmrg-E_direct|max={dev[(phi, V)]:.1e} "
          f"minE_conv={row['min_E_converged']} minE_nonconv={row['min_E_nonconverged']}")
    for s in row["states"]:
        print("    ", s)
json.dump(out, open("data/compare_direct.json", "w"), indent=1)
