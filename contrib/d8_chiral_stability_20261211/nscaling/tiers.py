"""Decompose the projected actual vertex by tier: C restricted to H4 two-body monomials whose lowest orbital is j
(and split cross-junction vs one-cell).  Usage: python3 tiers.py FERMI_JSON MODEL_JSON"""
import sys, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "d8_fragility_20261211" / "rg"))
from apply import load_fermi, model_terms
fs, fd = load_fermi(sys.argv[1])
two, _, md = model_terms(sys.argv[2])
n = md["n"]
groups = {}
for t in two:
    W, *modes = t
    lo = min(m[1] for m in modes)
    cross = len({m[0] for m in modes}) > 1
    groups.setdefault((lo, cross), []).append(t)
out = {}
for key in sorted(groups):
    G = np.where(fs.mis < fs.Lambda, fs.gamma_from_twobody(groups[key]), 0)
    C = float(np.abs(fs.dimless(G)).max())
    mx = max(abs(t[0]) for t in groups[key])
    out[f"lowest_orb_{key[0]}_{'cross' if key[1] else 'onecell'}"] = dict(C=C, max_coef=mx, terms=len(groups[key]))
    print(key, "C=%.3e max|coef|=%.3e  n_terms=%d" % (C, mx, len(groups[key])))
w = np.array(fd["weights"]) if "weights" in fd else None
if w is not None:
    print("Fermi weights (max over points) by orbital:", ["%.1e" % x for x in w.max(0)])
print("v_min", fs.av.min())
