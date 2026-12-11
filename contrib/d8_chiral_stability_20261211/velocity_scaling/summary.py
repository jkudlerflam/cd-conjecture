"""Collect velocity, vertex, HF, Luttinger-positivity and induced-vertex scales into data/summary.json; print tables.
Runtime: ~5 s. Needs data/velocities.json, data/vertex_channels.json, data/hf_*_N8192.json (velocities_vertices.py,
hf_shift.py) and ../nscaling/data/tc_*.json.
Luttinger positivity: t_LL = smallest t at which V = diag|v| + s s^T Re Gam_abab t^2/(2 pi) (forward g2/g4 of the full
H4, all Fermi points) has a non-positive eigenvalue (demixing / phase-separation instability of the forward sector)."""
import sys, json, glob
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
NS = HERE.parent / "nscaling" / "data"
sys.path.insert(0, str(HERE.parents[1] / "d8_fragility_20261211" / "rg"))
from apply import load_fermi, model_terms  # noqa: E402
from velocities_vertices import MODELS  # noqa: E402

V = json.load(open(HERE / "data" / "velocities.json"))
VC = {r["member"]: r for r in json.load(open(HERE / "data" / "vertex_channels.json"))}
TC = {}
for f in glob.glob(str(NS / "tc_*.json")):
    for r in json.load(open(f))["results"]:
        TC[r["member"]] = r
out = []
for r in V:
    m = r["member"]
    if r["beta"] != "pi/3":
        continue
    rec = dict(r)
    if m in TC:
        tc = TC[m]
        rec.update(C1_per_t2=float(tc["C1_per_t2"]), C2_per_t4=float(tc["C2_per_t4"]), c01_over_absT00=float(tc["c01_over_absT00"]),
                   t_pert=float(tc["t_pert"]), lam_c=tc["lam_c_tier0"], q4_min=tc["q4_min"],
                   t_flow_first_order=float(tc["t_c_first_order"]), t_flow_with_induced=float(tc["t_c_with_induced"]))
    if m in VC:
        vc = VC[m]
        rec["vertex_all_max_per_t2"] = max(vc["per_t2_all"].values())
        rec["vertex_cross_max_per_t2"] = max(vc["per_t2_cross"].values())
        rec["vertex_channels_per_t2"] = vc["per_t2_all"]
        fs, fd = load_fermi(str(NS / f"fermi_{m}.json"))
        two, _, _ = model_terms(NS / MODELS[r["n"]])
        G = fs.gamma_from_twobody(two)
        g = np.real(np.einsum('abab->ab', G)); np.fill_diagonal(g, 0.0)
        mineig = lambda t: np.linalg.eigvalsh(np.diag(fs.av) + np.outer(fs.s, fs.s) * g * t * t / (2 * np.pi)).min()
        lo, hi = 0.0, 1.0
        if mineig(hi) > 0:
            rec["t_LL"] = None
        else:
            for _ in range(200):
                mid = np.sqrt(lo * hi) if lo > 0 else hi / 1e6 if mineig(hi / 1e6) <= 0 else None
                if mid is None:
                    lo = hi / 1e6; continue
                (hi, lo) = (mid, lo) if mineig(mid) <= 0 else (hi, mid)
                if hi / max(lo, 1e-300) < 1.0001:
                    break
            rec["t_LL"] = hi
        hfp = HERE / "data" / f"hf_fermi_{m}_N8192.json"
        if hfp.exists():
            h = json.load(open(hfp))
            rec.update(hf_dk_res_per_t2=float(h["all"]["max_dk_res_per_t2"]), hf_dmu_per_t2=float(h["all"]["dmu"]),
                       hf_tier0_only_dk_res_per_t2=float(h["tier0"]["max_dk_res_per_t2"]), t_HF=float(h["all"]["t_HF"]),
                       hf_over_q_per_t2=float(h["all"]["max_dk_res_per_t2"]) / h["q4_min"])
            h4 = HERE / "data" / f"hf_fermi_{m}_N4096.json"
            if h4.exists():
                rec["hf_N_convergence"] = float(json.load(open(h4))["all"]["max_dk_res_per_t2"]) / rec["hf_dk_res_per_t2"]
    out.append(rec)
# fits on the plateau (B) members and all members
B = {2: 6, 3: 10, 4: 14, 5: 18, 6: 21, 8: 30, 10: 38, 11: 41, 12: 40, 14: 47}
fit = {}
for key in ("v_min", "C1_per_t2", "c01_over_absT00", "t_pert"):
    xs = [(r["n"], np.log10(abs(r[key]))) for r in out if key in r and r.get(key)]
    if len(xs) > 3:
        n_, y = np.array(xs).T
        fit[key] = dict(quadratic=np.polyfit(n_, y, 2).tolist(), linear=np.polyfit(n_, y, 1).tolist())
json.dump(dict(members=out, fits_log10_vs_n=fit), open(HERE / "data" / "summary.json", "w"), indent=1, default=float)
hdr = "member F vmin/vmax v_min C1/t2 cross/t2 HFdk/q/t2 C2/t4 t_LL t_HF t_flow1 t_pert"
print(hdr)
for r in out:
    f = lambda k: ("%.2e" % r[k]) if r.get(k) is not None else "-"
    print(r["member"], r["F"], "%.3f" % r["vmin_over_vmax"], f("v_min"), f("C1_per_t2"), f("vertex_cross_max_per_t2"),
          f("hf_over_q_per_t2"), f("C2_per_t4"), f("t_LL"), f("t_HF"), f("t_flow_first_order"), f("t_pert"), r.get("hf_N_convergence"))
print(json.dumps(fit, indent=0))
# dimensionless couplings along the schedule t = t_pert(n) (deep-orbital validity edge)
print("along t = t_pert: member  C1 t^2   C2 t^4   (HF dk/q) t^2   cross t^2")
for r in out:
    if "t_pert" in r:
        tp = r["t_pert"]
        c2 = r["C2_per_t4"] * tp ** 4 if np.isfinite(r["C2_per_t4"]) else float("nan")
        print(r["member"], "%.1e %.1e %s %s" % (r["C1_per_t2"] * tp ** 2, c2,
              "%.1e" % (r["hf_over_q_per_t2"] * tp ** 2) if "hf_over_q_per_t2" in r else "-",
              "%.1e" % (r["vertex_cross_max_per_t2"] * tp ** 2) if "vertex_cross_max_per_t2" in r else "-"))
