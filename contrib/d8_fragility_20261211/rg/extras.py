"""Sextic resonances (free dimension 3) and the n=2 COEFFICIENT member without its pair-sum cutoff. Writes extras.json."""
import json
import numpy as np
from apply import load_fermi, model_terms
out = {}
for nm in ["coef2", "wall2", "wall3", "wall6", "wall10", "chiral11"]:
    fs, fd = load_fermi(f"fermi_{nm}.json")
    sx = fs.sextic_processes(tol=1e-3, max_out=100000)
    exact = [p for p in sx if p["mismatch"] < 1e-12]
    out[nm] = dict(n_sextic_below_1em3=len(sx), n_sextic_exact=len(exact),
                   smallest=[(p["out"], p["inn"], p["mismatch"]) for p in sx[:5]])
    print(nm, len(sx), "exact", len(exact), out[nm]["smallest"][:3], flush=True)
# coef_n2: treat the near-resonant J as exact (what would happen without chi)
fs, fd = load_fermi("fermi_model_coef_n2.json")
two, _, _ = model_terms("../vertices/model_coef_n2.json")
G = fs.gamma_from_twobody(two)
G = np.where(fs.mis < fs.Lambda, G, 0.0)
C = np.abs(fs.dimless(G)).max()
fs.mis[fs.mis < 1e-3] = 0.0
fs.switch = np.array([])
lam = 1e-4 / C
r = fs.flow(lam * G, 1e9, threshold=1.0)
out["coef_n2_if_exact"] = dict(reason=r["reason"], s_star=r["l_end"] * lam * C)
print(out["coef_n2_if_exact"])
json.dump(out, open("extras.json", "w"), indent=1, default=float)
