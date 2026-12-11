"""Collect tables for README: free c_eff(l), crossover N*, DMRG c vs V. Writes summary.json."""
import glob, json
import numpy as np

F = {"coef_n2": 2, "wall_n2": 2, "wall_n3": 3, "wall_n4": 2, "wall_n5": 3, "wall_n6": 4, "wall_n10": 6,
     "chiral_n11_V1": 9, "bands_n11_D64": 5, "control_F2": 2}
xi = {d["member"]: d["xi_max"] for d in json.load(open("data/xi_coef_wall_dyadic_chiral.json"))} \
    if glob.glob("data/xi_coef_wall_dyadic_chiral.json") else {}
out = {"free": [], "dmrg": []}
print("## free: member, F, xi, N*(5%), c_eff at l = 10, 30, 100, 300, 1000, lmax")
for f in sorted(glob.glob("data/free_*_N*.json")):
    r = json.load(open(f))
    m = r["member"]; Fm = F.get(m)
    cw = r["c_window"]
    ls = np.array([l for l, _ in cw]); cs = np.array([c for _, c in cw])
    bad = np.where(np.abs(cs - Fm) > 0.05*Fm)[0]
    if len(bad) == 0:
        Nstar = int(ls[0])
    elif bad[-1] == len(ls) - 1:
        Nstar = f"> {int(ls[-1])} (2l window)"
    else:
        Nstar = int(ls[bad[-1] + 1])
    pick = {L: round(float(np.interp(L, ls, cs)), 3) for L in (10, 30, 100, 300, 1000) if L <= ls[-1]}
    row = dict(member=m, N_ring=r["N"], F=Fm, xi=xi.get(m), N_star=Nstar, c_at=pick, c_last=(int(ls[-1]), round(float(cs[-1]), 3)))
    print(row)
    out["free"].append(row)
print("## dmrg band proxies: dc = 6 * slope of [S_int(x) - S_free(x)] vs ln chord (window-averaged), c = F + dc")
for f in sorted(glob.glob("data/dmrg_*.json")):
    r = json.load(open(f))
    Fm = len(r["kfs"]) if r["kfs"] else 2
    N = r["Ncell"]
    dS = np.array(r["S_cells"]) - np.array(r["S_free_cells"])
    x = np.arange(1, N)
    dcs = []
    for lo, hi in ((0.2, 0.8), (0.25, 0.75), (0.3, 0.7), (0.15, 0.85)):
        pass
    from estimator_test import est
    for lo, hi in ((0.2, 0.8), (0.25, 0.75), (0.3, 0.7), (0.15, 0.85)):
        sel = (x >= lo*N) & (x <= hi*N)
        X = np.log(2*N/np.pi*np.sin(np.pi*x[sel]/N))
        A = np.vstack([X, np.ones(sel.sum())]).T
        dcs.append(6*np.linalg.lstsq(A, dS[sel], rcond=None)[0][0])
    sm = [est(r["S_cells"], N, w) - est(r["S_free_cells"], N, w) for w in (2, 4)]
    dcs += sm
    row = dict(model=r["model"], F=Fm, V=r["param"], N=N, dc=round(float(np.mean(dcs)), 3),
               dc_spread=round(float(np.ptp(dcs)), 3), c_fit=round(r["c_fit"], 3),
               c_fit_free=round(r["c_fit_free"], 3), c_cal=round(Fm*r["c_fit"]/r["c_fit_free"], 3),
               trunc=r["trunc_err"], chi=r["max_bond"], filling=r["filling"])
    print(row)
    out["dmrg"].append(row)
json.dump(out, open("summary.json", "w"), indent=1)
