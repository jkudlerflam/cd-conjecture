"""Apply the fragility tool to a member: Fermi data (fermi_<name>.json) + interaction.
Interaction = vertices/ model file (actual t^14 junction, couplings per t^2) or a generic one.
Usage: python3 apply.py FERMI_JSON MODEL_JSON|generic:<spec> [OUT]"""
import json, sys
import numpy as np
from fragility import FermiSet


def load_fermi(path, Lambda_max=0.1):
    d = json.load(open(path))
    u = np.array([[complex(*z) for z in p] for p in d["psi"]])
    fs0 = FermiSet(d["k"], d["v"], u=u, snap=1e-300)
    Lam = min(fs0.min_sep / 2, Lambda_max)
    return FermiSet(d["k"], d["v"], u=u, Lambda=Lam, snap=1e-300, k_str=d["k_str"]), d


def model_terms(path):
    d = json.load(open(path))
    n = int(d["n"])
    m = lambda p: (0, p) if p < n else (1, p - n)
    two, three = [], []
    for S, Sp, c in d["H4_normal_ordered_over_absT00"]:
        if len(S) == 2:
            two.append((c, m(S[0]), m(S[1]), m(Sp[1]), m(Sp[0])))
        elif len(S) == 3:
            three.append((c, [m(x) for x in S], [m(x) for x in Sp]))
    return two, three, d


def summary(fs, G, tol=1e-3):
    """Per-unit-coupling data: forward matrix, processes, dims shifts."""
    procs = [p for p in fs.quartic_processes(G, tol=tol) if p["amp"] > 1e-14 * max(1, np.abs(G).max())]
    lam = 1e-6 / max(np.abs(fs.dimless(G)).max(), 1e-300)  # tiny scale -> first-order dimension shifts
    L, dims = fs.cosine_dims(lam * G, procs)
    for d in dims:
        d["dim_shift_per_unit"] = (d["dim"] - d["dim_free"]) / lam
        d["amp_dimless_per_unit"] = float(np.abs(fs.dimless(G)[tuple(list(d["out"]) + list(d["inn"]))]))
        d.pop("dim"); d.pop("amp")
    g = np.real(np.einsum('abab->ab', G))
    gt = g / (np.pi * (fs.av[:, None] + fs.av[None, :]))
    np.fill_diagonal(gt, 0)
    return dict(forward_g=g.tolist(), forward_dimless_max=float(np.abs(gt).max()),
                vertex_dimless_max=float(np.abs(fs.dimless(G)).max()), processes=dims)


def flow_scan(fs, G, lams, lsys=np.inf, lcap=None):
    out = []
    for lam in lams:
        lmax = min(lsys, lcap if lcap else 1e9)
        r = fs.flow(lam * G, lmax, threshold=1.0)
        out.append(dict(lam=lam, reason=r["reason"], l_end=r["l_end"], gmax=float(r["gmax"]),
                        xi_cells=float(np.exp(r["l_end"]) / fs.Lambda) if r["reason"] == "strong" else None))
    return out
