"""[numerical] Fixed (t-independent) margins of the n = 2 COEFFICIENT (chiral) member that enter the
constant lambda_bar of a Porta-Scola-Singh / Mastropietro-Porta type theorem.

Band units: energy t^12 |T00|, length one cell.  The free symbol h(k) is t-independent
(NORMAL_FORM: "all these controls are fixed as t -> 0"), so every margin computed here is a
property of the member, not of t.  Input: ../../d8_rg_matching_20261211/numerics/model_n2.json
(via its model.py), cross-checked against ../../d8_fragility_20261211/rg/fermi_coef2.json.

Run:  python3 margins.py   (about 5 s)   -> margins.json
"""
import itertools, json, sys
from pathlib import Path
import numpy as np
import mpmath as mp

HERE = Path(__file__).resolve().parent
NUM = HERE.parents[1] / "d8_rg_matching_20261211" / "numerics"
sys.path.insert(0, str(NUM))
import model as M  # noqa: E402

mp.mp.dps = 50
TWOPI = 2 * np.pi
wrap = lambda x: (x + np.pi) % TWOPI - np.pi


def hmp(k):
    T = mp.matrix(M.T.tolist())
    e = mp.exp(1j * k)
    H = mp.matrix(2, 2)
    for i in range(2):
        for j in range(2):
            H[i, j] = e * T[i, j] + T[j, i] / e
    H[0, 0] += M.U; H[1, 1] += M.U
    H[0, 1] += 1j * M.CHI; H[1, 0] += -1j * M.CHI
    return H


def eig_mp(k):
    H = hmp(k)
    a, b, c, d = H[0, 0], H[0, 1], H[1, 0], H[1, 1]
    tr, det = a + d, a * d - b * c
    disc = mp.sqrt(tr * tr / 4 - det)
    return sorted([mp.re(tr / 2 - disc), mp.re(tr / 2 + disc)])


def main():
    ks = np.linspace(-np.pi, np.pi, 2_000_001)
    E = np.linalg.eigvalsh(M.h_free(ks))
    out = {}
    # Fermi points on either band (the two eigenbands are hybridized; each crosses mu = 0 twice)
    pts = []
    for b in range(2):
        s = np.sign(E[:, b])
        for i in np.where(s[1:] != s[:-1])[0]:
            f = lambda k, b=b: eig_mp(k)[b]
            k = mp.findroot(f, (mp.mpf(ks[i]), mp.mpf(ks[i + 1])), solver="anderson")
            pts.append((k, mp.diff(f, k), b))
    pts.sort(key=lambda p: p[0])
    kF = [p[0] for p in pts]; vF = [p[1] for p in pts]
    out["kF"] = [mp.nstr(k, 20) for k in kF]
    out["vF"] = [mp.nstr(v, 12) for v in vF]
    out["band_of_point"] = [p[2] for p in pts]
    out["v_min"] = float(min(abs(v) for v in vF))
    out["chirality_signs"] = [int(mp.sign(v)) for v in vF]
    # window Delta of PSS Assumption 2.1(i): smallest |critical value| of either band
    crit_all = []
    for b in range(2):
        eb = E[:, b]
        d = np.diff(eb)
        crit = np.where(np.sign(d[1:]) != np.sign(d[:-1]))[0] + 1
        crit_all += [float(eb[c]) for c in crit]
        out[f"band{b}_range"] = [float(eb.min()), float(eb.max())]
    out["critical_values"] = sorted(set(round(c, 12) for c in crit_all), key=abs)[:6]
    Delta = min(abs(c) for c in crit_all)
    out["window_Delta"] = Delta
    out["min_band_separation"] = float(np.min(E[:, 1] - E[:, 0]))
    # PSS (2.12) non-resonance gap gamma = min over non-trivial quadruples of |k1-k2-k3+k4| mod 2pi
    F = len(kF)
    kf = [float(k) for k in kF]
    best = []
    for w in itertools.product(range(F), repeat=4):
        w1, w2, w3, w4 = w
        if (w1 == w2 and w3 == w4) or (w1 == w3 and w2 == w4):
            continue
        g = abs(wrap(kf[w1] - kf[w2] - kf[w3] + kf[w4]))
        best.append((g, w))
    best.sort()
    g0, w0 = best[0]
    w1, w2, w3, w4 = w0
    gmp = kF[w1] - kF[w2] - kF[w3] + kF[w4]
    gmp = abs(gmp - 2 * mp.pi * mp.nint(gmp / (2 * mp.pi)))
    out["gamma_nonres"] = mp.nstr(gmp, 15)
    out["gamma_attained_at"] = list(w0)
    out["next_gammas"] = sorted(set(round(b[0], 9) for b in best))[:6]
    out["min_fermi_separation"] = float(min(abs(wrap(kf[i] - kf[j])) for i in range(F) for j in range(i + 1, F)))
    # energy scales
    gam = float(gmp)
    out["mismatch_energy_v_gamma"] = out["v_min"] * gam
    r0 = gam / 8
    out["r0_choice_gamma_over_8"] = r0
    out["IR_entry_energy_v_r0"] = out["v_min"] * r0
    out["dyadic_scales_bandwidth_to_v_r0"] = float(np.log2(4.0 / (out["v_min"] * r0)))
    out["dyadic_scales_window_to_v_r0"] = float(np.log2(Delta / (out["v_min"] * r0)))
    # cross-check with d8_fragility rg/fermi_coef2.json
    ref = json.loads((HERE.parents[1] / "d8_fragility_20261211" / "rg" / "fermi_coef2.json").read_text())
    out["crosscheck_kF_maxdiff_vs_fermi_coef2"] = float(max(abs(float(a) - float(b)) for a, b in zip(kF, ref["k_str"])))
    out["crosscheck_v_maxreldiff"] = float(max(abs(float(a) - b) / abs(b) for a, b in zip(vF, ref["v"])))
    # size of the t^2 interaction in band units (one-body and two-body coefficients)
    out["H4_max_onebody_coef"] = float(max(abs(c) for c, *_ in M.ONEBODY))
    out["H4_max_twobody_coef"] = float(max(abs(W) for W, *_ in M.TWOBODY))
    out["H4_sum_abs_twobody"] = float(sum(abs(W) for W, *_ in M.TWOBODY))
    # t-dependent quantities for reference (band units)
    T00 = 5.487003368083006e-20
    tab = []
    for t in [1e-3, 3e-4, 1e-4, 8e-5, 3e-5, 1e-5]:
        lam = t ** 5
        tab.append(dict(t=t,
                        coupling_t2_times_maxH4=t * t * out["H4_max_twobody_coef"],
                        coupling_over_vmin=t * t * out["H4_max_twobody_coef"] / out["v_min"],
                        W_decay_rate_band_units=(lam / 256) / (t ** 12 * T00),
                        W_density_band_units_per_CK=2 * t ** 15 / (t ** 12 * T00)))
    out["t_table"] = tab
    (HERE / "margins.json").write_text(json.dumps(out, indent=1))
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
