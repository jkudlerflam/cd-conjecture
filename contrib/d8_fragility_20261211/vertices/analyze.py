"""[numerical] Fermi points/velocities of the leading band and the scale structure of H4.
usage: python3 analyze.py MEMBER...   -> summary.json (merged)
Band: h(k) = e^{ik}T + e^{-ik}T^T + uI + i chi (E-E^T) (units |T00|); Fermi points = zeros of det h(k)
found with mpmath (dps 80) by sign changes of the eigenvalues on a k grid + root polishing.
"""
import json, sys
from pathlib import Path
import mpmath as mp
import numpy as np
from cellblocks import op_matrix

HERE = Path(__file__).resolve().parent
mp.mp.dps = 80


def band_levels(T, u, chi, k):
    n = len(T)
    z = mp.expj(k)
    H = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            H[i, j] = z * T[i][j] + mp.conj(z) * T[j][i]
        H[i, i] += u
        if i + 1 < n:
            H[i, i+1] += 1j * chi
            H[i+1, i] -= 1j * chi
    ev = mp.eighe(H, eigvals_only=True) if hasattr(mp, "eighe") else mp.eigh(H, eigvals_only=True)
    return sorted([mp.re(e) for e in ev])


def fermi(T, u, chi, nk=800):
    ks = [2 * mp.pi * (j + mp.mpf(1) / 3) / nk for j in range(nk)]
    lev = [band_levels(T, u, chi, k) for k in ks]
    pts = []
    n = len(T)
    for j in range(nk):
        a, b = lev[j], lev[(j + 1) % nk]
        for lvl in range(n):
            if (a[lvl] < 0) != (b[lvl] < 0):
                k0, k1 = ks[j], ks[j] + 2 * mp.pi / nk
                f = lambda k: band_levels(T, u, chi, k)[lvl]
                kf = mp.findroot(f, (k0, k1), solver="anderson")
                h = mp.mpf(10) ** -30
                v = (f(kf + h) - f(kf - h)) / (2 * h)
                pts.append((float(kf % (2 * mp.pi)), float(v), lvl))
    return pts


def main(names):
    out_path = HERE / "summary.json"
    summ = json.loads(out_path.read_text()) if out_path.exists() else {}
    for name in names:
        d = json.loads((HERE / f"model_{name}.json").read_text())
        n = d["n"]
        T = [[mp.mpf(x) for x in row] for row in d["T_over_absT00_str"]]
        pts = fermi(T, mp.mpf(d["u_over_absT00"]), mp.mpf(d["chi_over_absT00"]))
        vs = [abs(p[1]) for p in pts]
        terms = d["H4_normal_ordered_over_absT00"]
        R = [t for t in terms if t[0] and all(p >= n for p in t[0] + t[1])]
        Lc = [t for t in terms if t[0] and all(p < n for p in t[0] + t[1])]
        X = [t for t in terms if t[0] and t not in R and t not in Lc]
        HR = op_matrix(R, 2 * n, list(range(n, 2 * n)))
        HL = op_matrix(Lc, 2 * n, list(range(n)))
        evR = np.linalg.eigvalsh(HR)
        Wmax = max(abs(t[2]) for t in R)
        summ[name] = {
            "n": n, "abs_T00_lambda2g2": d["abs_T00_in_lambda2g2_units"],
            "fermi_points": [{"k": p[0], "v_over_absT00": p[1], "level_from_bottom": p[2]} for p in pts],
            "F_points": len(pts), "v_max": max(vs), "v_min": min(vs),
            "body_counts": d["body_counts"],
            "right_cell_max_coef": Wmax, "right_cell_diag": np.diag(HR).tolist(),
            "right_cell_eigs": evR.tolist(),
            "left_cell_max_coef": max(abs(t[2]) for t in Lc), "left_cell_diag": np.diag(HL).tolist(),
            "cross_max_coef": max(abs(t[2]) for t in X),
            "W_abs_lambda2g4": Wmax * d["abs_T00_in_lambda2g2_units"],
            "W_over_vmin": Wmax / min(vs), "cross_over_vmin": max(abs(t[2]) for t in X) / min(vs),
            "t_window_W": (min(vs) / Wmax) ** 0.5,
        }
        s = summ[name]
        print(f"{name}: F={len(pts)} v=[{min(vs):.3e},{max(vs):.3e}] W={Wmax:.4e} cross={s['cross_max_coef']:.3e} "
              f"W/v={s['W_over_vmin']:.3e} sqrt(v/W)={s['t_window_W']:.2e} bodies={d['body_counts']}")
    out_path.write_text(json.dumps(summ, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
