"""[heuristic RG] One-loop patch flow (d8_fragility rg/fragility.py, unchanged) for the n=2 COEFFICIENT member
with the bare vertex  G(t) = t^2 G1 + t^4 G_ind,  where
  G1    = projection of the t^14 two-body part of H4 (vertices/model_coef_n2.json) on the 4 Fermi points,
  G_ind = projection of H_ind = (1/2) sum_{x,r} V_ind(r) c^dag_{x,1} c^dag_{x+r,1} c_{x+r,1} c_{x,1},
          V_ind from chi00.json (second order in the giant n_R0 n_R1 coupling, orbital 0 integrated out).
`--rpa_half` uses the audit's normalisation V_ind/2 (sweep6 induced.py) for comparison.
Outputs: t_c (largest t with no dimensionless coupling reaching 1 before the last switch-off), and at
t = 1e-5, 3e-5, 8e-5 the max dimensionless vertex over all scales (the 'smallness constant'),
both over the flowing (resonant) entries and over all bare entries at l=0. Writes flow_induced.json (~1-2 min).
"""
import json, sys, time
import numpy as np
from common import HERE, CONTRIB
from apply import load_fermi, model_terms

T0 = time.time()
RG = CONTRIB / "d8_fragility_20261211" / "rg"
fs, fd = load_fermi(str(RG / "fermi_model_coef_n2.json"))
two, _, _ = model_terms(str(CONTRIB / "d8_fragility_20261211" / "vertices" / "model_coef_n2.json"))
G1 = fs.gamma_from_twobody(two)
chi = json.load(open(HERE / "chi00.json"))
ind_terms = [(0.5 * V, (0, 1), (int(r), 1), (int(r), 1), (0, 1))
             for r, V in zip(chi["r"], chi["Vind_r_per_t4"]) if r != 0]
Gi_full = fs.gamma_from_twobody(ind_terms)
mis = fs.mis
Lam = fs.Lambda
act = mis < Lam
pos = mis[(mis > 0) & act]
lmax = np.log(Lam / pos.min()) + 1.0


def bare(t, fac):
    return t ** 2 * G1 + fac * t ** 4 * Gi_full


def run(t, fac, record=None):
    G = np.where(act, bare(t, fac), 0)
    return fs.flow(G, lmax, threshold=1.0, record=record)


def tcrit(fac, lo=1e-7, hi=3e-3):
    ok = lambda t: run(t, fac)["reason"] == "lmax"
    assert ok(lo) and not ok(hi)
    for _ in range(30):
        mid = np.sqrt(lo * hi)
        lo, hi = (mid, hi) if ok(mid) else (lo, mid)
    return np.sqrt(lo * hi)


out = dict(status="[heuristic RG] one-loop patch flow, fragility.py unchanged; Lambda=%.3g, l_max=%.4f" % (Lam, lmax))
d1 = np.abs(fs.dimless(G1))
di = np.abs(fs.dimless(Gi_full))
out["per_t2_first_order"] = dict(max_dimless_all=float(d1.max()), max_dimless_active=float((d1 * act).max()),
                                 pair_tunnel_0312=float(abs(G1[0, 3, 1, 2])))
out["per_t4_induced"] = dict(max_dimless_all=float(di.max()), max_dimless_active=float((di * act).max()),
                             pair_tunnel_0312=float(abs(Gi_full[0, 3, 1, 2])),
                             ratio_induced_over_first_at_t=None)
out["ratio_pair_tunnel_induced_over_first_per_t2"] = float(abs(Gi_full[0, 3, 1, 2] / G1[0, 3, 1, 2]))
print(out, flush=True)
out["t_c"] = {}
for name, fac in (("first_order_only", 0.0), ("with_induced", 1.0), ("with_induced_audit_half", 0.5)):
    out["t_c"][name] = float(tcrit(fac))
    print(name, out["t_c"][name], "%.0fs" % (time.time() - T0), flush=True)
out["runs"] = []
for t in (1e-5, 3e-5, 5e-5, 8e-5):
    for name, fac in (("first_order_only", 0.0), ("with_induced", 1.0), ("with_induced_audit_half", 0.5)):
        r = run(t, fac, record=0.05)
        hist = np.array(r["history"])
        gb = bare(t, fac)
        rec = dict(t=t, vertex=name, reason=r["reason"], l_end=float(r["l_end"]),
                   max_dimless_over_scales_active=float(hist[:, 1].max()),
                   l_at_max=float(hist[hist[:, 1].argmax(), 0]),
                   max_dimless_bare_active=float(hist[0, 1]),
                   max_dimless_bare_all_entries=float(np.abs(fs.dimless(gb)).max()),
                   growth_factor=float(hist[:, 1].max() / hist[0, 1]))
        out["runs"].append(rec)
        print(rec, flush=True)
out["runtime_s"] = time.time() - T0
json.dump(out, open(HERE / "flow_induced.json", "w"), indent=1)
