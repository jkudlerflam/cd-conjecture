"""[heuristic RG] One-loop critical couplings for chiral members (d8_fragility rg/fragility.py, unchanged).
Usage: python3 rg_n.py FERMI_JSON [MODEL_JSON|-] [NRANDOM]  -> data/rg_<name>[_<model>].json
Directions (each normalised to unit max dimensionless vertex, entries with mismatch >= Lambda dropped):
  actual: the t^14 junction H4 (per t^2, |T00| units) from MODEL_JSON, if given;
  NN Fermi-orbital density V1 = +1 / -1; NN total density +1 / -1; NRANDOM random orbital-resolved
  intra-cell + nearest-cell density-density sets (normal(0,1) coefficients, seed 7).
lam_c = largest overall factor such that no active dimensionless vertex reaches 1 before l_last + 1
(l_last = last switch-off ln(Lambda/q)).  For the actual vertex t_c = sqrt(lam_c / C), C = max dimensionless per t^2."""
import sys, json, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
RG = HERE.parents[1] / "d8_fragility_20261211" / "rg"
sys.path.insert(0, str(RG))
from apply import load_fermi, model_terms  # noqa: E402

path = sys.argv[1]
model = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != "-" else None
nrand = int(sys.argv[3]) if len(sys.argv) > 3 else 4
fs, fd = load_fermi(path)
n = len(fd["psi"][0])
w = np.array([[a * a + b * b for a, b in p] for p in fd["psi"]])
f = int(np.bincount(w.argmax(1)).argmax())
dirs = []
if model:
    two, three, md = model_terms(model)
    assert not three
    dirs.append(("actual H4 (per t^2)", two))
dirs += [("V1>0 NN Fermi orbital", [(1.0, (0, f), (1, f), (1, f), (0, f))]),
         ("V1<0 NN Fermi orbital", [(-1.0, (0, f), (1, f), (1, f), (0, f))]),
         ("V>0 NN total density", [(1.0, (0, i), (1, j), (1, j), (0, i)) for i in range(n) for j in range(n)]),
         ("V<0 NN total density", [(-1.0, (0, i), (1, j), (1, j), (0, i)) for i in range(n) for j in range(n)])]
rng = np.random.default_rng(7)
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
nonfwd = [(a, b, c, d) for a in range(fs.P) for b in range(a + 1, fs.P) for c in range(fs.P) for d in range(c + 1, fs.P)
          if {a, b} != {c, d} and fs.mis[a, b, c, d] < fs.Lambda]
qmin = min(fs.mis[x] for x in nonfwd) if nonfwd else None
exact = [x for x in nonfwd if fs.mis[x] == 0]
out = dict(fermi=Path(path).name, model=Path(model).name if model else None, n=n, P=fs.P, fermi_orbital=f,
           Lambda=fs.Lambda, l_last_switch=l_last, q_min_active=qmin, exact_nonforward=len(exact),
           v_min=float(fs.av.min()), results=[])
for name, terms in dirs:
    t0 = time.time()
    G = fs.gamma_from_twobody(terms)
    G = np.where(fs.mis < fs.Lambda, G, 0.0)
    D = np.abs(fs.dimless(G))
    C = float(D.max())
    G1 = G / C
    lc = fs.critical_scale(G1, l_last + 1.0, 1.0, lo=1e-4, hi=10.0, iters=16)
    # which channel runs away just above lam_c
    r = fs.flow(lc * 1.05 * G1, l_last + 1.0, threshold=1.0)
    top = np.unravel_index(np.argmax(np.abs(fs.dimless(r["G"]) * fs.mask_at(r["l_end"]))), G.shape)
    rec = dict(direction=name, C=C, lam_c=lc, l_runaway=r["l_end"], reason=r["reason"],
               top="".join(fs.label(i) for i in top[:2]) + "<-" + "".join(fs.label(i) for i in top[2:]),
               top_mismatch=float(fs.mis[top]), s=time.time() - t0)
    if name.startswith("actual"):
        rec["t_c_first_order"] = float(np.sqrt(lc / C))
    out["results"].append(rec)
    print(json.dumps(rec), flush=True)
tag = Path(path).stem.replace("fermi_", "")
if model:
    tag += "_" + Path(model).stem.replace("model_", "")
json.dump(out, open(HERE / "data" / f"rg_{tag}.json", "w"), indent=1, default=float)
