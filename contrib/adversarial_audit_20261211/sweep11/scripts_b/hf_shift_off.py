"""First-order Hartree-Fock shift of the Fermi points by the t^14 junction H4 (per t^2, band units), single mu.

Usage: python3 hf_shift.py FERMI_JSON MODEL_JSON N [u chi]    (mpmath, dps = 30 + 6n; N k-points, midpoint rule)
Free correlators <c^dag_{x,p} c_{x+r,q}> (r = -1, 0, 1) of h(k) = e^{ik}T + e^{-ik}T^T + uI + i chi J at mu = 0 (T from
the model file, 25 digits); Wick decomposition of every one- and two-body monomial of H4 -> Sigma(k) = sum_r S_r e^{ikr}.
delta E_a = <psi_a|Sigma(k_a)|psi_a>, single mu fixed by the filling, residual delta k_a = (dE_a - dmu)/v_a.
Reports per t^2: dmu, max|dk_res|, and the same for tier-0 (c01 n_R0 n_R1 + its one-body partners n_R0, n_R1) and
for the rest; t_HF = sqrt(q4_min/4 / max|dk_res|) (rg_matching / chiral_numerics criterion |dk| < q/4).
Output: data/hf_<fermi name>_N<N>.json
"""
import sys, json, time, os
OFF = os.environ.get("OFF", "0.5")
from pathlib import Path
import mpmath as mp
HERE = Path(__file__).resolve().parent


def main(fermi, model, N, u=None, chi=None):
    t0 = time.time()
    fd = json.load(open(fermi)); md = json.load(open(model))
    n = int(md["n"])
    mp.mp.dps = 30 + 6 * n
    T = mp.matrix([[mp.mpf(x) for x in row] for row in md["T_over_absT00_str"]])
    if u is None:
        u = mp.mpf(10) ** (-int(fd["e"])); chi = mp.mpf(fd["chi_over_absT00"])
    u, chi = mp.mpf(u), mp.mpf(chi)
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, i] = u
        if i + 1 < n:
            M[i, i + 1] = 1j * chi; M[i + 1, i] = -1j * chi
    # correlators C[r][p][q] = <c^dag_{x,p} c_{x+r,q}> = (1/N) sum_k e^{ikr} P(k)_{qp}
    C = {r: mp.matrix(n, n) for r in (-1, 0, 1)}
    for j in range(N):
        k = 2 * mp.pi * (j + mp.mpf(OFF)) / N - mp.pi
        H = mp.expj(k) * T + M + mp.expj(-k) * T.T
        E, Q = mp.eighe(H)
        for b in range(n):
            if E[b] < 0:
                for p in range(n):
                    for q in range(n):
                        val = Q[q, b] * mp.conj(Q[p, b])
                        for r in (-1, 0, 1):
                            C[r][p, q] += mp.expj(k * r) * val / N
    mode = lambda m: (0, m) if m < n else (1, m - n)
    corr = lambda A, B: C[B[0] - A[0]][A[1], B[1]]          # <c^dag_A c_B>

    def sigma(terms):
        S = {r: mp.matrix(n, n) for r in (-1, 0, 1)}
        def add(coef, A, B):  # coef c^dag_A c_B, summed over junctions -> symbol entry (A orb, B orb) e^{ik(B-A)}
            r = B[0] - A[0]
            S[r][A[1], B[1]] += coef
        for Sx, Sp, cs in terms:
            c = mp.mpf(cs)
            if len(Sx) == 1:
                add(c, mode(Sx[0]), mode(Sp[0]))
            elif len(Sx) == 2:
                A, B, Cc, D = mode(Sx[0]), mode(Sx[1]), mode(Sp[1]), mode(Sp[0])
                add(c * corr(A, D), B, Cc); add(c * corr(B, Cc), A, D)
                add(-c * corr(A, Cc), B, D); add(-c * corr(B, D), A, Cc)
        return S

    allt = [(S, Sp, c) for (S, Sp, _), (_, _, c) in zip(md["H4_normal_ordered_over_absT00"], md["H4_normal_ordered_over_absT00_str"])]
    tier0 = [x for x in allt if (sorted(x[0]) == [n, n + 1] and sorted(x[1]) == [n, n + 1]) or (x[0] == x[1] and len(x[0]) == 1 and x[0][0] in (n, n + 1))]
    rest = [x for x in allt if x not in tier0]
    ks = [mp.mpf(x) for x in fd["k_str"]]; vs = [mp.mpf(x) for x in fd["v"]]
    psis = [mp.matrix([mp.mpc(*z) for z in p]) for p in fd["psi"]]
    P = len(ks)
    # q4_min (non-forward quartic mismatch)
    q4 = min(abs(2 * mp.asin(mp.sin((ks[a] + ks[b] - ks[c] - ks[d]) / 2))) for a in range(P) for b in range(a + 1, P)
             for c in range(P) for d in range(c + 1, P) if {a, b} != {c, d})
    rec = dict(fermi=Path(fermi).name, model=Path(model).name, n=n, N=N, dps=mp.mp.dps, q4_min=float(q4),
               v=[float(x) for x in vs], occ_diag=[float(mp.re(C[0][p, p])) for p in range(n)])
    for nm, terms in [("all", allt), ("tier0", tier0), ("rest", rest)]:
        S = sigma(terms)
        herm = max(float(abs(S[0][i, j] - mp.conj(S[0][j, i]))) for i in range(n) for j in range(n))
        dE = []
        for a in range(P):
            Sk = S[0] + S[1] * mp.expj(ks[a]) + S[-1] * mp.expj(-ks[a])
            dE.append(mp.re((psis[a].H * Sk * psis[a])[0]))
        w = [1 / abs(v) for v in vs]
        dmu = sum(e * x for e, x in zip(dE, w)) / sum(w)
        dk = [(e - dmu) / v for e, v in zip(dE, vs)]
        mx = max(abs(x) for x in dk)
        rec[nm] = dict(dE=[mp.nstr(x, 6) for x in dE], dmu=mp.nstr(dmu, 6), dk_res=[mp.nstr(x, 6) for x in dk],
                       max_dk_res_per_t2=mp.nstr(mx, 6), max_dk_unshifted_per_t2=mp.nstr(max(abs(e / v) for e, v in zip(dE, vs)), 6),
                       t_HF=mp.nstr(mp.sqrt(q4 / 4 / mx), 6) if mx > 0 else "inf", herm_err_S0=herm)
    rec["s"] = time.time() - t0
    out = Path("/tmp/audit/sweep11/b") / f"hf_{Path(fermi).stem}_N{N}_off{OFF}.json"
    json.dump(rec, open(out, "w"), indent=1)
    print(json.dumps({k: rec[k] for k in ("fermi", "n", "N", "q4_min", "occ_diag", "s")}))
    for nm in ("all", "tier0", "rest"):
        print(nm, {k: rec[nm][k] for k in ("dmu", "max_dk_res_per_t2", "max_dk_unshifted_per_t2", "t_HF", "herm_err_S0")})


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], int(a[2]), *(a[3:5] if len(a) > 3 else []))
