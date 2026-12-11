"""Summarize DMRG runs: energies, entanglement at cell cuts (bond left of each interior wall),
c estimates, and the free logical band's exact entropies at the same N."""
import json, glob, sys
import numpy as np
from band import transfer
from free_reference import cell_entropies, cc_fit

def summary(f):
    r = json.load(open(f)); p = r["p"]; n, N = p["n"], p["N"]
    cuts = [c*(n+3)-1 for c in range(1, N)]
    T = transfer(n, p["D"], p["a"], p["w"], p.get("termination", 0.0))
    Sf, _ = cell_entropies(T/np.abs(T).max(), N)
    out = []
    for run in r["runs"]:
        S = np.array(run["S"])[cuts]
        out.append(dict(file=f, chi=run["chi"], E=run["E"], S_cells=S.round(4).tolist(),
                        Smid=float(S[N//2-1]), c_cc=cc_fit(S, N, max(1, N//8)),
                        n1_cells=(np.array(run["n1"]).reshape(N, n+2)[:, 1:-1].round(3).tolist() if "n1" in run else None)))
    return dict(p=p, free_S_cells=Sf.round(4).tolist(), free_Smid=float(Sf[N//2-1]),
                free_c_cc=cc_fit(Sf, N, max(1, N//8)), runs=out,
                seed=dict(E_seed=r.get("E_seed"), S_logical=r.get("S_logical")))

if __name__ == "__main__":
    allres = []
    for f in sorted(glob.glob("runs/*dmrg*.json") + glob.glob("runs/seeded*.json")):
        try:
            s = summary(f)
        except Exception as e:
            print(f, "skip", e); continue
        allres.append(s)
        p = s["p"]
        print("%s  n=%d N=%d lam=%g g=%g U=%g | free Smid=%.3f cCC=%.2f" % (f, p["n"], p["N"], p["lam"], p["g"], p["U"], s["free_Smid"], s["free_c_cc"]))
        for r in s["runs"]:
            print("   chi=%d E=%.13f Smid=%.4f cCC=%.2f S=%s" % (r["chi"], r["E"], r["Smid"], r["c_cc"], r["S_cells"]))
            if r["n1_cells"]:
                print("     n1 per cell (interior bits):", r["n1_cells"])
    json.dump(allres, open("summary.json", "w"), indent=1)
