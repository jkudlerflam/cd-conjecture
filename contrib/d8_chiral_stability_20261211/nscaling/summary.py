"""Collect proc_*.json and tc_*.json into data/summary.json and print the README tables."""
import json, glob
from chiral_members import HERE
proc = {}
for f in glob.glob(str(HERE / "data" / "proc_chiral_*_bpi_3.json")):
    r = json.load(open(f)); proc[r["name"]] = r
tc = {}
for f in sorted(glob.glob(str(HERE / "data" / "tc_*.json"))):
    for r in json.load(open(f))["results"]:
        tc[r["member"]] = r
rows = []
for name, p in sorted(proc.items(), key=lambda kv: (kv[1]["n"], kv[1]["e"])):
    t = tc.get(name, {})
    row = dict(name=name, n=p["n"], e=p["e"], F=p["F"], v_min=p["v_min"], v_max=p["v_max"], q4_min=p["q4_min"],
               q4_proc=p["q4_min_process"], q4_dbl=p["q4_min_with_doubles"], nq=p["n_quartic_below"], q6=p["q6_min"],
               n6=p["n_sextic_below"], abs_T00=p["abs_T00"], **{k: t.get(k) for k in (
                   "l_last", "c01_over_absT00", "c01_source", "C1_per_t2", "C2_per_t4", "lam_c_tier0", "t_c_first_order",
                   "t_c_with_induced", "t_pert", "t_c_estimate", "lam_c_generic")})
    rows.append(row)
json.dump(rows, open(HERE / "data" / "summary.json", "w"), indent=1)
def g(x, f="%.1e"):
    if isinstance(x, str):
        import mpmath as mp
        m = mp.mpf(x)
        if abs(m) > 1e300 or (m != 0 and abs(m) < 1e-300):
            return mp.nstr(m, 2)
        x = float(m)
    return (f % x) if isinstance(x, (int, float)) else "–"
print("| n | e | F | v_min | v_max | q4_min (process) | #q4 < 1e-3 / 1e-4 | q6_min | #q6 < 1e-3 | ln(Λ/q4_min) |")
print("|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|")
for r in rows:
    print(f"| {r['n']} | {r['e']} | {r['F']} | {g(r['v_min'])} | {g(r['v_max'])} | {g(r['q4_min'],'%.2e')} ({r['q4_proc']}) | "
          f"{r['nq']['0.001']} / {r['nq']['0.0001']} | {g(r['q6'])} | {r['n6']['0.001']} | {g(r['l_last'],'%.1f')} |")
print()
print("| n | e | F | c01/abs(T00) | C1 per t² | λ_c (tier-0) | λ_c generic (V1>0, V1<0, rnd0, rnd1) | t_c first order | t_c with induced | t_pert | t_c estimate |")
print("|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|")
for r in rows:
    if r["C1_per_t2"] is None:
        continue
    gen = ", ".join("%.2f" % v for v in r["lam_c_generic"].values())
    print(f"| {r['n']} | {r['e']} | {r['F']} | {g(r['c01_over_absT00'])}{'' if r['c01_source']=='actual' else '*'} | {g(r['C1_per_t2'])} | "
          f"{g(r['lam_c_tier0'],'%.3f')} | {gen} | {g(r['t_c_first_order'])} | {g(r['t_c_with_induced'])} | {g(r['t_pert'])} | {g(r['t_c_estimate'])} |")
