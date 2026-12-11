"""Adversary (Typhon HF convergence): complete singularity map of the correlator integrand.

P_occ(k) (and so every correlator integrand) is analytic in k except where h(k) has a zero eigenvalue, i.e. at the
zeros of det h(k). With z = e^{ik}, z^n det h = det(z^2 T + z M + T^T) is a degree-2n polynomial: its 2n roots are
ALL the possible features. Roots on |z| = 1 are Fermi points; a root at z = exp(i theta - kappa) is a feature of
width ~|kappa| centred at theta. Also: the distance of each feature to adv_hf_check.py's base breakpoints.
Usage: python3 det_roots.py FERMI_JSON MODEL_JSON [dps]
"""
import sys, json
import mpmath as mp


def main(fermi, model, dps=250):
    fd = json.load(open(fermi)); md = json.load(open(model))
    n = int(md["n"]); mp.mp.dps = dps
    T = mp.matrix([[mp.mpf(x) for x in r] for r in md["T_over_absT00_str"]])
    u = mp.mpf(10) ** (-int(fd["e"])); chi = mp.mpf(fd["chi_over_absT00"])
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, i] = u
        if i + 1 < n:
            M[i, i + 1] = 1j * chi; M[i + 1, i] = -1j * chi
    deg = 2 * n; Np = 4 * deg
    pts = [mp.expj(2 * mp.pi * j / Np) for j in range(Np)]
    vals = [mp.det(z * z * T + z * M + T.T) for z in pts]
    coef = [sum(vals[j] * mp.expj(-2 * mp.pi * j * m / Np) for j in range(Np)) / Np for m in range(Np)]
    resid = max(abs(c) for c in coef[deg + 1:])
    poly = [coef[m] for m in range(deg, -1, -1)]  # highest first
    roots = mp.polyroots(poly, maxsteps=2000, extraprec=4 * dps)
    out = []
    geo = [s * mp.pi / 2 + d * mp.mpf(10) ** (-m / mp.mpf(2)) for s in (-1, 1) for d in (-1, 1) for m in range(1, 9 * n + 4)]
    ks = sorted(mp.mpf(k) for k in fd["k_str"])
    base = sorted(set([-mp.pi, mp.pi, -mp.pi / 2, mp.pi / 2] + ks + [g for g in geo if abs(g) < mp.pi]))
    for z in roots:
        th = mp.arg(z); ka = mp.log(abs(z))
        i = max(j for j in range(len(base)) if base[j] <= th) if th >= base[0] else 0
        a, b = base[i], base[min(i + 1, len(base) - 1)]
        dist = min(abs(th - x) for x in base)
        # Bernstein parameter of the base interval [a,b] for a singularity at th + i*kappa (worst case, 1 panel)
        hw = (b - a) / 2; w = (mp.mpc(th, ka) - (a + b) / 2) / hw if hw else mp.mpc(0)
        rho = abs(w + mp.sqrt(w - 1) * mp.sqrt(w + 1)) if hw else mp.mpf(1)
        out.append(dict(theta=mp.nstr(th, 25), kappa=mp.nstr(ka, 8), abs_kappa=float(abs(ka)), base_interval=[mp.nstr(a, 20), mp.nstr(b, 20)],
                        interval_width=mp.nstr(b - a, 6), dist_to_nearest_breakpoint=mp.nstr(dist, 6), bernstein_rho_single_panel=mp.nstr(rho, 10)))
    out.sort(key=lambda r: mp.mpf(r["theta"]))
    detk = lambda k: mp.re(mp.det(mp.expj(k) * T + M + mp.expj(-k) * T.T))
    # sign changes of det on a uniform grid as an extra check on the count of Fermi points
    G = 1 << 14
    sg = [mp.sign(detk(-mp.pi + 2 * mp.pi * (j + mp.mpf(1) / 3) / G)) for j in range(G)]
    nchg = sum(1 for j in range(G) if sg[j] != sg[(j + 1) % G])
    res = dict(dps=dps, poly_coeff_residual=mp.nstr(resid, 5), leading=mp.nstr(abs(poly[0]), 8), roots=out,
               file_fermi_points=[mp.nstr(k, 20) for k in ks], n_det_sign_changes_uniform_16384=nchg,
               n_unit_circle_roots=sum(1 for r in out if r["abs_kappa"] < 1e-30))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], int(a[2]) if len(a) > 2 else 250)
