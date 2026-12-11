"""Ground-state branch selection near g_c(q) [numerical]. Pools every iDMRG state computed at (phi, V)
(cold starts data/idmrg_*.json, seeded runs data/branch_*.json, data/warm_*.json), labels each state locked
(xi_1/xi_chi < 0.6) or unlocked, and extrapolates each branch E(chi) = E_inf + a/xi_chi^2 (xi_chi = max(xi_0, xi_2)).
With a single state in a branch, a is taken from the V = 0 free-fermion calibration (a = 0.087 for c = 2) or
from the locked q = 0 run at the same V (c = 1). Writes data/compare.json."""
import json, glob, re
import numpy as np
from band import fermi, mismatch

pts = {}
def add(phi, V, chi, E, x0, x1, x2, src):
    xc = max(x0 if x0 < 1e4 else 0, x2)
    lab = "locked" if x1 / xc < 0.6 else "unlocked"
    pts.setdefault((round(phi, 3), round(V, 2)), []).append(dict(chi=chi, E=E, xc=xc, xi1=x1, lab=lab, src=src))

for fn in glob.glob("data/idmrg_*.json"):
    d = json.load(open(fn))
    if d.get("skipped"):
        continue
    for r in d["runs"]:
        add(d["phi"], d["V"], r["chi"], r["E"], r["xi"], r["xi1"], r["xi2"], fn.split("/")[-1])
for fn in glob.glob("data/branch_*.json"):
    d = json.load(open(fn))
    for r in d["runs"]:
        add(d["phi"], d["V"], r["chi"], r["E"], r["xi0"], r["xi1"], r["xi2"], fn.split("/")[-1])

def einf(states, a_default):
    # use the best (lowest-E) state per chi, then fit if >= 2 distinct chi with chi >= 48
    best = {}
    for s in states:
        if s["chi"] >= 48 and (s["chi"] not in best or s["E"] < best[s["chi"]]["E"]):
            best[s["chi"]] = s
    S = [best[c] for c in sorted(best)]
    if not S:
        return None, None
    if len(S) >= 2:
        S = S[-3:]
        A = np.c_[np.ones(len(S)), [s["xc"] ** -2 for s in S]]
        e, a = np.linalg.lstsq(A, [s["E"] for s in S], rcond=None)[0]
        if a < 0:   # non-variational ordering (unconverged); fall back
            e = S[-1]["E"] - a_default / S[-1]["xc"] ** 2
        return float(e), [s["chi"] for s in S]
    return float(S[-1]["E"] - a_default / S[-1]["xc"] ** 2), [S[-1]["chi"]]

out = []
for (phi, V), st in sorted(pts.items(), key=lambda x: (x[0][1], x[0][0])):
    L = [s for s in st if s["lab"] == "locked"]; U = [s for s in st if s["lab"] == "unlocked"]
    eL, cL = einf(L, 0.03); eU, cU = einf(U, 0.087)
    q = abs(mismatch(fermi(phi, 0.25)[0]))
    gs = None if eL is None or eU is None else ("locked" if eL < eU else "unlocked")
    if gs is None:
        gs = "locked*" if eU is None else "unlocked*"   # * = only one branch seen (chi >= 48)
    out.append(dict(phi=phi, q=q, V=V, E_locked=eL, chis_locked=cL, E_unlocked=eU, chis_unlocked=cU, gs=gs,
                    dE=None if eL is None or eU is None else eL - eU))
    print(f"V={V:+.2f} q={q:.3f} E_L={eL} {cL} E_U={eU} {cU} -> {gs}" + (f"  dE={eL-eU:+.2e}" if eL is not None and eU is not None else ""))
json.dump(out, open("data/compare.json", "w"), indent=1)
