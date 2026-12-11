"""Adversary (Typhon HF convergence): exceptional points of h(k) = all possible non-analyticities of the occupied projector.

The occupied projector P(k) is analytic except where an occupied and an unoccupied eigenvalue of the analytically
continued h(k) collide (exceptional points; real-k Fermi points are where an eigenvalue crosses 0 and give the jump).
Those are zeros of the discriminant D(z) = prod_{i<j}(E_i - E_j)^2, z = e^{ik}; z^{n(n-1)} D(z) is a polynomial of degree
2n(n-1) = 24 for n = 4. Sample on the unit circle, inverse-DFT, polyroots. For each root k* = theta + i*kappa: the
eigenvalues of h(theta) (real k), the double eigenvalue E* at k*, whether the colliding pair straddles 0 (occ/unocc ->
real singularity of P) and, for adv_hf_check.py's breakpoints with PANELS = 16 and 64, the containing sub-panel and the
Gauss-Legendre geometric-convergence factor rho^(-2*nodes) (Bernstein ellipse) for nodes = 64, 128.
Usage: python3 disc_roots.py FERMI_JSON MODEL_JSON [dps]
"""
import sys, json
import mpmath as mp


def main(fermi, model, dps=400):
    fd = json.load(open(fermi)); md = json.load(open(model))
    n = int(md["n"]); mp.mp.dps = dps
    T = mp.matrix([[mp.mpf(x) for x in r] for r in md["T_over_absT00_str"]])
    u = mp.mpf(10) ** (-int(fd["e"])); chi = mp.mpf(fd["chi_over_absT00"])
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, i] = u
        if i + 1 < n:
            M[i, i + 1] = 1j * chi; M[i + 1, i] = -1j * chi
    h = lambda k: mp.expj(k) * T + M + mp.expj(-k) * T.T
    D = n * (n - 1); deg = 2 * D; Np = 4 * deg
    vals = []
    for j in range(Np):
        k = 2 * mp.pi * j / Np
        E = mp.eighe(h(k))[0]
        d = mp.mpf(1)
        for a in range(n):
            for b in range(a + 1, n):
                d *= (E[a] - E[b]) ** 2
        vals.append(mp.expj(k * D) * d)
    coef = [sum(vals[j] * mp.expj(-2 * mp.pi * j * q / Np) for j in range(Np)) / Np for q in range(Np)]
    resid = max(abs(c) for c in coef[deg + 1:]) / max(abs(c) for c in coef[:deg + 1])
    roots = mp.polyroots(coef[deg::-1], maxsteps=10000, extraprec=4 * dps)
    ks = sorted(mp.mpf(k) for k in fd["k_str"])
    geo = [s * mp.pi / 2 + d * mp.mpf(10) ** (-m / mp.mpf(2)) for s in (-1, 1) for d in (-1, 1) for m in range(1, 9 * n + 4)]
    base = sorted(set([-mp.pi, mp.pi, -mp.pi / 2, mp.pi / 2] + ks + [g for g in geo if abs(g) < mp.pi]))
    out = []
    for z in roots:
        th = mp.arg(z); ka = -mp.log(abs(z))
        Er = mp.eighe(h(th))[0]; Er = [Er[i] for i in range(n)]
        Ec = mp.eig(h(mp.mpc(th, ka)), left=False, right=False)
        pr = min(((abs(Ec[a] - Ec[b]), a, b) for a in range(n) for b in range(a + 1, n)), key=lambda x: x[0])
        Es = (Ec[pr[1]] + Ec[pr[2]]) / 2
        # real-k eigenvalues nearest to E* (two of them) and their signs
        near = sorted(Er, key=lambda e: abs(e - mp.re(Es)))[:2]
        straddle = (near[0] < 0) != (near[1] < 0)
        rec = dict(theta=mp.nstr(th, 22), kappa=mp.nstr(ka, 8), E_star=mp.nstr(Es, 8), coll_gap=mp.nstr(pr[0], 3),
                   E_real_theta=[mp.nstr(e, 6) for e in Er], straddles_zero=bool(straddle),
                   theta_minus_pi_half=mp.nstr(abs(th) - mp.pi / 2, 8))
        i = max([j for j in range(len(base)) if base[j] <= th] or [0]); i = min(i, len(base) - 2)
        a, b = base[i], base[i + 1]
        rec["base_interval"] = [mp.nstr(a, 22), mp.nstr(b, 22)]
        for PAN in (16, 64):
            w = (b - a) / PAN; j = int(mp.floor((th - a) / w)); j = min(max(j, 0), PAN - 1)
            pa = a + j * w; pb = pa + w
            ww = (mp.mpc(th, ka) - (pa + pb) / 2) / (w / 2)
            rho = abs(ww + mp.sqrt(ww - 1) * mp.sqrt(ww + 1))
            if rho < 1:
                rho = 1 / rho
            rec[f"panels{PAN}"] = dict(width=mp.nstr(w, 5), rho=mp.nstr(rho, 12),
                                       gl_factor_64=mp.nstr(rho ** (-128), 4), gl_factor_128=mp.nstr(rho ** (-256), 4))
        out.append(rec)
    out.sort(key=lambda r: mp.mpf(r["theta"]))
    print(json.dumps(dict(dps=dps, degree=deg, coef_resid_rel=mp.nstr(resid, 4), roots=out), indent=1))


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], int(a[2]) if len(a) > 2 else 400)
