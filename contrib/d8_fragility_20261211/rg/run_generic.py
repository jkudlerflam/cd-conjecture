"""[heuristic RG] Generic short-range density-density interactions at the exact Fermi data of a member.
Interaction directions: V1 n_{x,f} n_{x+1,f} (f = Fermi orbital) with both signs, and random orbital-resolved
intra-cell + nearest-cell density-density couplings (both signs). The one-loop flow is homogeneous of degree 2 in the
couplings, so for exactly resonant sets the fate depends only on the direction: we report s* = lam*C*l_strong (C = max
dimensionless vertex per unit lam), or 'stable' if nothing reaches O(1) by s = S_MAX.
For non-resonant (chiral) sets we report the critical dimensionless coupling lam*C below which nothing reaches 1
before all near-resonant terms switch off (l_q = ln(Lambda/q)).
Usage: python3 run_generic.py fermi_<name>.json NRANDOM"""
import json, sys
import numpy as np
from apply import load_fermi

S_MAX = 400.0
path = sys.argv[1]; nrand = int(sys.argv[2]) if len(sys.argv) > 2 else 6
fs, fd = load_fermi(path)
n = len(fd["psi"][0])
w = np.array([[a * a + b * b for a, b in p] for p in fd["psi"]])
f = int(np.bincount(w.argmax(1)).argmax())
rng = np.random.default_rng(7)
dirs = [("V1>0 (Fermi orbital NN)", [(1.0, (0, f), (1, f), (1, f), (0, f))]),
        ("V1<0 (Fermi orbital NN)", [(-1.0, (0, f), (1, f), (1, f), (0, f))])]
for r in range(nrand):
    terms = []
    for i in range(n):
        for j in range(n):
            terms.append((rng.normal(), (0, i), (1, j), (1, j), (0, i)))
            if i < j:
                terms.append((rng.normal(), (0, i), (0, j), (0, j), (0, i)))
    dirs.append((f"random #{r}", terms))
sw = fs.switch[fs.switch > 0]
l_last = float(sw.max()) if len(sw) else 0.0
exact = np.any((fs.mis == 0) & (np.abs(np.einsum('abcd->abcd', np.ones((fs.P,) * 4))) > 0))
out = dict(member=fd["name"], fermi_orbital=f, Lambda=fs.Lambda, l_last_switch=l_last, results=[])
sel = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else range(len(dirs))
tag = "" if len(sys.argv) <= 3 else "_" + sys.argv[3].replace(",", "_")
for name, terms in [dirs[i] for i in sel]:
    G = fs.gamma_from_twobody(terms)
    G = np.where(fs.mis < fs.Lambda, G, 0.0)
    C = float(np.abs(fs.dimless(G)).max())
    G1 = G / C  # unit direction
    D1 = fs.dimless(G1)
    exact_nf = [(a, b, c, d) for a in range(fs.P) for b in range(a + 1, fs.P) for c in range(fs.P) for d in range(c + 1, fs.P)
                if fs.mis[a, b, c, d] == 0 and {a, b} != {c, d} and abs(D1[a, b, c, d]) > 1e-9]
    rec = dict(direction=name, C=C, exact_nonforward=len(exact_nf))
    if exact_nf:
        # small lam so that near-resonant terms (if any) have switched off long before strong coupling
        lam = 1e-3
        r = fs.flow(lam * G1, l_last + S_MAX / lam, threshold=1.0)
        top = np.unravel_index(np.argmax(np.abs(fs.dimless(r["G"]))), G.shape)
        rec.update(reason=r["reason"], s_star=r["l_end"] * lam if r["reason"] == "strong" else None,
                   top="".join(fs.label(i) for i in top[:2]) + "<-" + "".join(fs.label(i) for i in top[2:]))
    else:
        lc = fs.critical_scale(G1, l_last + 1.0, 1.0, lo=1e-4, hi=10.0, iters=18)
        rec.update(lam_c=lc, l_last=l_last)
    out["results"].append(rec)
    print(json.dumps(rec), flush=True)
json.dump(out, open(path.replace("fermi_", "generic_").replace(".json", tag + ".json"), "w"), indent=1, default=float)
