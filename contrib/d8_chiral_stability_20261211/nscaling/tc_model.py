"""[heuristic RG] t_c(n) for chiral members from the tier-0 vertex model, plus induced vertex and perturbativity.
Usage: python3 tc_model.py n:e [n:e ...]   (members already analysed by processes.py; beta = pi/3)
Ingredients (see README):
 * c01(n): coefficient of n_{R0} n_{R1} in the t^14 junction (|T00| units).  Actual for n <= 5 (data/model_chiralrail_*),
   for n > 5 c01_abs(n) = c01_abs(5) * 4^(-7(n-5)) (observed ratio 6.17e-5, 6.12e-5, 6.11e-5 -> 4^-7 for n=2..5) over the
   exact |T00(n)|.  This one monomial reproduces the full projected H4 to <= 1.1% at n = 2..5 (tier0_check.py).
 * first order: C1 = max dimensionless projected vertex per t^2 of c01 n_{x,0} n_{x,1}; lam_c from the one-loop flow
   (fragility.py) in that direction; t_c1 = sqrt(lam_c / C1).
 * induced (second order in c01, orbital-0 fluctuations integrated out): proxy kappa * c01^2 n_{x,1} n_{x+1,1} per t^4,
   kappa calibrated so that the COEFFICIENT n = 2 member reproduces chiral_numerics' 5.02e14 per t^4.
   t_c2 solves C1 t^2 + C2 t^4 = lam_c.
 * perturbativity of the deep orbitals: 2|c01|/2 t^2 chi00(pi) < 0.1 with chi00(pi) = 0.851 (chiral_numerics, n = 2;
   the top-left block of T/|T00| is n-independent) -> t_pert = sqrt(0.1 / (0.851 |c01|)).
 * generic directions (V1 NN Fermi orbital +-, two random orbital-resolved sets): lam_c only (no absolute scale)."""
import sys, json, time
from pathlib import Path
import numpy as np
import mpmath as mp
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "d8_fragility_20261211" / "rg"))
from apply import load_fermi, model_terms  # noqa: E402

C01 = {}
for n, f in [(2, "model_chiralrail_n2.json"), (3, "model_chiralrail_n3.json"), (4, "model_chiralrail_n4_arb.json"),
             (5, "model_chiralrail_n5_arb.json")]:
    two, _, md = model_terms(HERE / "data" / f)
    c = sum(t[0] for t in two if sorted([t[1], t[2]]) == [(1, 0), (1, 1)] and sorted([t[3], t[4]]) == [(1, 0), (1, 1)])
    C01[n] = (c, float(md["abs_T00_in_lambda2g2_units"]))


def c01_over_absT00(n, absT00):
    if n in C01:
        return C01[n][0], "actual"
    c5, a5 = C01[5]
    return mp.mpf(c5) * a5 * mp.mpf(4) ** (-7 * (n - 5)) / absT00, "extrapolated 4^-7 per bit"


def Cmax(fs, terms):
    G = np.where(fs.mis < fs.Lambda, fs.gamma_from_twobody(terms), 0.0)
    return G, float(np.abs(fs.dimless(G)).max())


def kappa():
    rg = HERE.parents[1] / "d8_fragility_20261211"
    fs, fd = load_fermi(str(rg / "rg" / "fermi_model_coef_n2.json"))
    two, _, md = model_terms(rg / "vertices" / "model_coef_n2.json")
    c = sum(t[0] for t in two if sorted([t[1], t[2]]) == [(1, 0), (1, 1)] and sorted([t[3], t[4]]) == [(1, 0), (1, 1)])
    _, Cp = Cmax(fs, [(c * c, (0, 1), (1, 1), (1, 1), (0, 1))])
    return 5.02e14 / Cp, c


def run(n, e, K):
    t0 = time.time()
    name = f"chiral_n{n}_e{e}_bpi_3"
    fs, fd = load_fermi(str(HERE / "data" / f"fermi_{name}.json"))
    absT00 = mp.mpf(fd["abs_T00"])
    c01, how = c01_over_absT00(n, absT00)
    # unit-coefficient projections, scaled in mpmath (c01 overflows float64 beyond n ~ 10)
    G1, C1u = Cmax(fs, [(float(np.sign(c01)), (0, 0), (0, 1), (0, 1), (0, 0))])
    _, C2u = Cmax(fs, [(1.0, (0, 1), (1, 1), (1, 1), (0, 1))])
    C1 = mp.mpf(abs(c01)) * C1u
    C2 = mp.mpf(K) * mp.mpf(c01) ** 2 * C2u
    sw = fs.switch[fs.switch > 0]
    l_last = float(sw.max()) if len(sw) else 0.0
    lam = fs.critical_scale(G1 / C1u, l_last + 1.0, 1.0, lo=1e-4, hi=10.0, iters=14)
    mp.mp.dps = 30
    tc1 = mp.sqrt(lam / C1)
    x = 2 * lam / (C1 + mp.sqrt(C1 * C1 + 4 * C2 * lam))   # x = t^2 solving C1 x + C2 x^2 = lam
    tc2 = mp.sqrt(x)
    tpert = mp.sqrt(mp.mpf(0.1) / (mp.mpf(0.851) * abs(mp.mpf(c01))))
    c01 = mp.mpf(c01)
    gen = {}
    w = np.array([[a * a + b * b for a, b in p] for p in fd["psi"]])
    f = int(np.bincount(w.argmax(1)).argmax())
    rng = np.random.default_rng(7)
    dirs = [("V1>0", [(1.0, (0, f), (1, f), (1, f), (0, f))]), ("V1<0", [(-1.0, (0, f), (1, f), (1, f), (0, f))])]
    for r in range(2):
        terms = []
        for i in range(n):
            for j in range(n):
                terms.append((rng.normal(), (0, i), (1, j), (1, j), (0, i)))
                if i < j:
                    terms.append((rng.normal(), (0, i), (0, j), (0, j), (0, i)))
        dirs.append((f"random#{r}", terms))
    for nm, terms in dirs:
        G, C = Cmax(fs, terms)
        gen[nm] = float(fs.critical_scale(G / C, l_last + 1.0, 1.0, lo=1e-4, hi=10.0, iters=14))
    nonfwd = [fs.mis[a, b, c, d] for a in range(fs.P) for b in range(a + 1, fs.P) for c in range(fs.P) for d in range(c + 1, fs.P)
              if {a, b} != {c, d}]
    rec = dict(member=name, n=n, e=e, F=int((fs.v > 0).sum()), v_min=float(fs.av.min()), Lambda=fs.Lambda,
               q4_min=float(min(nonfwd)), l_last=l_last, abs_T00=mp.nstr(absT00, 6), c01_over_absT00=mp.nstr(c01, 6), c01_source=how,
               C1_per_t2=mp.nstr(C1, 6), C2_per_t4=mp.nstr(C2, 6), lam_c_tier0=lam, t_c_first_order=mp.nstr(tc1, 6),
               t_c_with_induced=mp.nstr(tc2, 6), t_pert=mp.nstr(tpert, 6), t_c_estimate=mp.nstr(min(tc2, tpert), 6), lam_c_generic=gen, s=time.time() - t0)
    print(json.dumps(rec, default=str), flush=True)
    return rec


if __name__ == "__main__":
    K, ccoef = kappa()
    print(json.dumps(dict(kappa=K, c01_coef_n2=ccoef)), flush=True)
    out = [run(int(a.split(":")[0]), int(a.split(":")[1]), K) for a in sys.argv[1:]]
    tag = "_".join(a.replace(":", "e") for a in sys.argv[1:])
    json.dump(dict(kappa=K, results=out), open(HERE / "data" / f"tc_{tag}.json", "w"), indent=1, default=str)
