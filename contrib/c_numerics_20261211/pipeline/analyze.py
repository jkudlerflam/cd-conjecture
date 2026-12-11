"""Apply cfit estimators to the DMRG calibration data (data/dmrg_*.json); prints markdown table rows."""
import json
import os

import numpy as np

import cfit as cf

HERE = os.path.dirname(os.path.abspath(__file__))


def load(job):
    p = os.path.join(HERE, "data", f"dmrg_{job}.json")
    return json.load(open(p)) if os.path.exists(p) else []


def v_xxz(D):
    g = np.arccos(D)
    return np.pi / 2 if D == 1 else (np.pi / 2) * np.sin(g) / g


def finite_rows(runs, label, c_true, v, rung=False):
    out = []
    mid = {}
    for r in runs:
        L = r["L"]
        S = np.array(r["S"])
        if rung:  # ladder: rung cuts after rung x = 1..L-1 sit after MPS site 2x-1
            S = S[1::2]
        x = np.arange(1, L)
        mid[L] = (x, S)
        e = cf.c_open(S, L, x, nfreq=3)
        row = dict(model=label, L=L, c=e.value, stat=e.stat, sys=e.sys, chi=r["chi"])
        if L // 2 in mid:
            xh, Sh = mid[L // 2]
            row["dbl"] = cf.c_doubling(S[L // 2 - 1], Sh[L // 4 - 1])
            row["dbl_avg"] = cf.c_doubling_avg(S, x, L, Sh, xh)
        out.append(row)
    Ls = np.array([r["L"] for r in runs], float)
    E0 = np.array([r["E0"] for r in runs])
    cas = cf.casimir_fit(Ls, E0, "open", extra=(2,), drop=(0, 1)) if len(Ls) >= 4 else None
    for row in out:
        print(f"| {label} | {row['L']} | {row['c']:.3f} ± {row['stat']:.3f} ± {row['sys']:.3f} | "
              f"{row.get('dbl', np.nan):.3f} | {row.get('dbl_avg', np.nan):.3f} | {row['chi']} |")
    if cas is not None:
        print(f"|   Casimir (OBC, L={int(Ls.min())}-{int(Ls.max())}) {label}: A = {cas.value:.3f} ± {cas.stat:.3f} ± "
              f"{cas.sys:.3f}; v = {v:.4f}; A/v = {cas.value / v:.3f} ± {cas.err / v:.3f} (true c = {c_true}) |")
    return out, cas


def fes_rows(runs, label, bonds):
    xi = np.array([r["xi"] for r in runs])
    S = np.array([np.mean([r["S"][b] for b in bonds]) for r in runs])
    e = cf.c_fes(S, xi)
    e_hi = cf.c_fes(S[-5:], xi[-5:], drop=(0, 1))
    chis = [r["chi"] for r in runs]
    print(f"| FES {label} | chi {chis[0]}-{chis[-1]} | all: {e.value:.3f} ± {e.stat:.3f} ± {e.sys:.3f} | "
          f"largest 5: {e_hi.value:.3f} ± {e_hi.stat:.3f} ± {e_hi.sys:.3f} | xi_max = {xi[-1]:.0f} |")
    print("   local slopes 6 dS/dlog xi:", np.round(cf.local_slope(S, xi, 6)[1], 3))
    return e, e_hi


if __name__ == "__main__":
    xxz = load("xxz")
    for D in (0.0, 0.5, 1.0):
        finite_rows([r for r in xxz if r["Delta"] == D], f"XXZ Δ={D}", 1, v_xxz(D))
    finite_rows(load("uls"), "ULS SU(3)", 2, 2 * np.pi / 3)
    lad = load("ladder")
    for JB in (0.1, 0.01):
        rows = [r for r in lad if r["JB"] == JB]
        if rows:
            finite_rows(rows, f"2×XX J_B={JB}", 2, 1 + JB, rung=True)
        for r in rows:  # exact reference: two independent open XX chains (free fermions)
            L = r["L"]
            C = cf.ff_ground_correlation(cf.ff_hopping_matrix(L, {1: -0.5}, "open"))
            Sx = 2 * cf.ff_profile(C, 1, [L // 2])[0]
            Eex = (1 + JB) * float(np.sum(np.minimum(np.linalg.eigvalsh(cf.ff_hopping_matrix(L, {1: -0.5}, "open")), 0)))
            print(f"   ladder J_B={JB} L={L}: S_mid DMRG {r['S'][L - 1]:.5f} exact {Sx:.5f};"
                  f" E0 DMRG {r['E0']:.8f} exact {Eex:.8f}")
    xe = load("xxzE")
    for D in (0.0, 0.5, 1.0):
        rows = [r for r in xe if r["Delta"] == D]
        if len(rows) >= 5:
            Ls = np.array([r["L"] for r in rows], float); E0 = np.array([r["E0"] for r in rows])
            cas = cf.casimir_fit(Ls, E0, "open", extra=(2,))
            print(f"|   Casimir (OBC, L={int(Ls.min())}-{int(Ls.max())}, {len(Ls)} sizes) XXZ Δ={D}: A = {cas.value:.3f} ± "
                  f"{cas.stat:.3f} ± {cas.sys:.3f}; A/v = {cas.value / v_xxz(D):.3f} ± {cas.err / v_xxz(D):.3f} |")
    if load("ixxz"):
        fes_rows(load("ixxz"), "XXZ Δ=0.5", (0, 1))
    if load("iuls"):
        fes_rows(load("iuls"), "ULS", (0, 1, 2))
    if load("iladder"):
        fes_rows(load("iladder"), "2×XX J_B=0.1", (0, 2))
