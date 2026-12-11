"""Fermi points, velocities and separations of the leading logical bands (high precision).

Method: P(z) = det(z^2 T + z M + T^T) (degree 2n) interpolated at 2n+1 unit-circle points with mpmath at
dps digits; unit-modulus roots = Fermi points (z = e^{ik}); velocity by Hellmann-Feynman on the null vector
of h(k_a), v_a = psi^dag (i e^{ik} T - i e^{-ik} T^T) psi, in |T00| units per unit cell momentum.
"""
import json, sys
import mpmath as mp
from members import wall, coefficient_n2, chiral, equal_walk, dyadic_n11, chiral_arb


def to_mp(q):
    if isinstance(q, tuple):  # (mantissa, exponent) of an Arb midpoint
        return mp.ldexp(mp.mpf(int(q[0])), int(q[1]))
    return mp.mpf(int(q.p)) / int(q.q)


def mp_member(m):
    n = m["n"]
    T = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            T[i, j] = to_mp(m["T"][i][j] if m.get("T_is_manexp") else m["T"][i, j])
    M = mp.matrix(n, n)
    u, chi = to_mp(m["u"]), to_mp(m["chi"])
    for i in range(n):
        M[i, i] = u
        if i + 1 < n:
            M[i, i+1] = 1j*chi
            M[i+1, i] = -1j*chi
    return T, M


def h_of_k(T, M, k):
    z = mp.expj(k)
    return z*T + M + T.T/z  # T real


def fermi_data(m, dps):
    mp.mp.dps = dps
    n = m["n"]
    T, M = mp_member(m)
    deg = 2*n
    nodes = [mp.expj(2*mp.pi*j/(deg+1)) for j in range(deg+1)]
    vals = [mp.det(z*z*T + z*M + T.T) for z in nodes]
    # DFT interpolation of polynomial coefficients
    coeffs = [sum(vals[j]*nodes[j]**(-p) for j in range(deg+1))/(deg+1) for p in range(deg+1)]
    roots = mp.polyroots(coeffs[::-1], maxsteps=2000, extraprec=dps)
    pts = []
    for r in roots:
        if abs(abs(r) - 1) < mp.mpf(10)**(-dps//3):
            k = mp.arg(r)
            H = h_of_k(T, M, k)
            E, Q = mp.eighe(H)
            a = min(range(n), key=lambda i: abs(E[i]))
            psi = Q[:, a]
            dH = 1j*mp.expj(k)*T - 1j*mp.expj(-k)*T.T
            v = mp.re((psi.H*dH*psi)[0])
            pts.append((float(k), v, float(abs(E[a]))))
    pts.sort()
    return pts


def summarize(m, pts):
    ks = [p[0] for p in pts]
    vs = [p[1] for p in pts]
    absv = [abs(v) for v in vs]
    import math
    seps = []
    for i in range(len(ks)):
        d = (ks[(i+1) % len(ks)] - ks[i]) % (2*math.pi)
        seps.append(d)
    return dict(member=m["name"], n=m["n"], source=m["source"], abs_T00=mp.nstr(to_mp(m["abs_T00"]), 6),
                u_over_absT00=mp.nstr(to_mp(m["u"]), 4), chi_over_absT00=mp.nstr(to_mp(m["chi"]), 4),
                fermi_points=len(pts), expected=m["expected_points"],
                right_movers=sum(v > 0 for v in vs),
                k=[round(k, 12) for k in ks], v=[mp.nstr(v, 6) for v in vs],
                v_max=mp.nstr(max(absv), 6), v_min=mp.nstr(min(absv), 6),
                log10_vmin_over_vmax=float(mp.log10(min(absv)/max(absv))),
                min_fermi_separation=min(seps) if seps else None)


if __name__ == "__main__":
    which = sys.argv[1:] or ["wall"]
    out = []
    for w in which:
        if w == "wall":
            todo = [(wall(n), 60 + 8*n*n) for n in (2, 3, 4, 5, 6, 10)]
        elif w == "coef":
            todo = [(coefficient_n2(), 80)]
        elif w == "chiral":
            todo = [(chiral(), 700)]
        elif w == "dyadic":
            todo = [(dyadic_n11(), 300)]
        elif w == "chiral32":
            todo = [(chiral_arb(), 400)]
        elif w == "equal":
            todo = [(equal_walk(), 1200)]
        for m, dps in todo:
            s = summarize(m, fermi_data(m, dps))
            print(json.dumps(s), flush=True)
            out.append(s)
    json.dump(out, open(f"bands_{'_'.join(which)}.json", "w"), indent=1)
