"""Finite-Db symbol: convergence to the leading coefficient and Fermi points.

For each stored finite-Db block file (finite_blocks.py) of size n:
  * relative deviation of Db^2 M and Db^2 T_1 from the certified leading coefficients;
  * size of the last column of T_1 and of T_2 relative to max|T_1|;
  * Fermi points of the finite-Db symbol at the leading-order witness controls (same
    values in units of u(Db) = max|T_1(Db)|), and after re-solving the harmonic
    cancellation in the same control family at that Db, followed by the same detuning.
[numerical: binary64 blocks with PCG residual 1e-15]
Used for n = 3 (T_2 <= 2e-12 u omitted).  For n = 4 use witness_mp.py --db (60 digits, with T_2).
Usage: python3 finite_analysis.py n K witness.json
"""
import json, os, sys
from fractions import Fraction as F
import numpy as np
from scipy.optimize import least_squares
from bloch import profiles, det_fourier, det_fourier_mp, roots_on_circle, count_sign_changes
from witness import pair_gap, Problem, detune

HERE = os.path.dirname(os.path.abspath(__file__))


def load(n, K, Db):
    d = json.load(open(os.path.join(HERE, "data", "blocks_n%d_K%d_Db%g.json" % (n, K, Db))))
    return np.array(d["M"]), [np.array(t) for t in d["T"]], d


def main():
    n, K = int(sys.argv[1]), int(sys.argv[2])
    w = json.load(open(sys.argv[3]))
    keys = list(w["controls"])
    x_lead = np.array([float(F(w["controls"][k])) for k in keys])
    lead = json.load(open(os.path.join(HERE, "certificates", "blocks_leading_n%d.json" % n)))
    ML, TL = np.array(lead["M_float"]), np.array(lead["T_float"])
    uL = abs(TL).max()
    P = profiles(n)
    rows = []
    for Db in (3200.0, 800.0, 200.0, 50.0):
        try:
            M, Ts, d = load(n, K, Db)
        except FileNotFoundError:
            continue
        T1 = Ts[0]
        u = abs(T1).max()
        row = dict(Db=Db, states=d["states"],
                   rel_dev_M=float(abs(Db ** 2 * M - ML).max() / uL),
                   rel_dev_T1=float(abs(Db ** 2 * T1 - TL).max() / uL),
                   T1_last_column_over_max=float(abs(T1[:, -1]).max() / u),
                   T2_over_maxT1_boundary_cells=float(abs(np.array(d["eps"])[0:n, 2 * n:3 * n]).max() / u) if K >= 3 else None,
                   one_particle_g0_spread=d["g0_one_particle_spread"])
        Mn, Tn = M / u, [T / u for T in Ts]
        hp = n >= 4
        coeffs = (lambda C: det_fourier_mp(C, Tn)) if hp else (lambda C: det_fourier(C, Tn))
        Cmat = lambda x: Mn + sum(xi * P[k] for xi, k in zip(x, keys))
        c = coeffs(Cmat(x_lead))
        ks, _ = roots_on_circle(c, 1e-9)
        row["fermi_points_at_leading_witness"] = len(ks)
        row["sign_changes_at_leading_witness"] = count_sign_changes(Cmat(x_lead), Tn)[0]
        # re-tune: cancel harmonics 0..n-2 again in the same family, start from the witness
        R = (len(c) - 1) // 2
        top = n - 1
        def lower(x):
            cc = coeffs(Cmat(x))
            return np.array([cc[R].real] + [f(cc[R + j]) for j in range(1, top) for f in (np.real, np.imag)])
        best = None
        for start in [x_lead] + [x_lead * (1 + 0.1 * np.random.default_rng(s).normal(size=len(x_lead))) for s in range(10)]:
            r = least_squares(lower, start, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            cc = coeffs(Cmat(r.x))
            score = np.abs(r.fun).max() / abs(cc[R + top])
            if best is None or score < best[0]:
                best = (score, r.x, cc)
        score, xs, cc = best
        ks0, _ = roots_on_circle(cc, 1e-9)
        # detune (random directions incl. the imaginary exchange) to split the pair sums
        prob = Problem(n, tuple(keys), Db=Db)
        J = np.array([(lower(xs + 1e-7 * e) - lower(xs - 1e-7 * e)) / 2e-7 for e in np.eye(len(xs))]).T
        sc = abs(cc[R + top]) / max(np.linalg.norm(J, 2), 1e-300)
        gap, xb, kb = detune(prob, xs, 2 * top, sc, tries=300)
        bestd = (0 if kb is None else len(kb), gap, None if xb is None else xb.tolist())
        row.update(retuned_controls=xs.tolist(), retuned_residual_over_top=float(score),
                   retuned_fermi_points=len(ks0), retuned_harmonics_abs=[float(abs(cc[R + j])) for j in range(R + 1)],
                   detuned_fermi_points=bestd[0], detuned_pair_chord=bestd[1], detuned_controls=bestd[2],
                   witness_shift_relative=float(np.linalg.norm(xs - x_lead) / np.linalg.norm(x_lead)))
        rows.append(row)
        print(json.dumps({k: v for k, v in row.items() if k not in ("retuned_controls", "detuned_controls")}), flush=True)
    json.dump(dict(n=n, K=K, witness=w, rows=rows),
              open(os.path.join(HERE, "data", "finite_analysis_n%d_K%d_%s.json" % (n, K, w["name"])), "w"), indent=1)


if __name__ == "__main__":
    main()
