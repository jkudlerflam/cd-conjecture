"""Collects margins_hf.json, flow_induced.json, constants.json into the t-window table summary.json (seconds)."""
import json
import numpy as np
from common import HERE

m = json.load(open(HERE / "margins_hf.json"))
f = json.load(open(HERE / "flow_induced.json"))
c = json.load(open(HERE / "constants.json"))
D0 = m["free"]["Delta_ps0"]


def series(scheme, key):
    rows = [r for r in m["scan"] if r["scheme"] == scheme]
    return np.array([r["t"] for r in rows]), np.array([abs(r[key]) for r in rows])


def crossing(ts, ys, level):
    """log-log interpolation of the first t where y crosses level."""
    for i in range(len(ts) - 1):
        if ys[i] < level <= ys[i + 1]:
            a = (np.log(level) - np.log(ys[i])) / (np.log(ys[i + 1]) - np.log(ys[i]))
            return float(np.exp(np.log(ts[i]) + a * (np.log(ts[i + 1]) - np.log(ts[i]))))
    return None


out = dict(Delta_ps0=D0)
for sch in ("A_firstorder_mu0", "B_firstorder_fixedfill", "C_selfconsistent_fixedfill", "D_C_plus_induced_fock"):
    ts, dk = series(sch, "max_abs_dk")
    _, rel = series(sch, "dDelta_ps_over_Delta0")
    out[sch] = dict(t_maxdk_eq_Dps_over_4=crossing(ts, dk, D0 / 4), t_maxdk_eq_Dps=crossing(ts, dk, D0),
                    t_relchange_Dps_10pct=crossing(ts, rel, 0.1), t_relchange_Dps_50pct=crossing(ts, rel, 0.5),
                    fit_maxdk_coeff=dict(t2=float(np.median(dk / ts ** 2)), t4=float(np.median(dk / ts ** 4))))
out["rg_t_c"] = f["t_c"]
out["smallness"] = {"%g" % r["t"]: r["max_dimless_over_scales_active"] for r in f["runs"] if r["vertex"] == "with_induced"}
out["corollaryE_t1_as_written"] = c["t1_as_written_R1_deep"]
json.dump(out, open(HERE / "summary.json", "w"), indent=1)
print(json.dumps(out, indent=1))
