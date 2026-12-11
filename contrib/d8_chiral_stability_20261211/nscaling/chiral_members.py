"""Chiral members of the d = 8 family (d8_arbitrary_chirality recipe) and their free Fermi data.

Member (n, e, beta): a = 4, w = 1/2, unit termination V = 1, D = 4^(n+4) (audit_intervals.py rails),
u = 10^-e |T00|, chi = beta*u.  Symbol (units t^12 |T00|): h(k) = e^{ik}T + e^{-ik}T^T + uI + i chi J,
J = upper shift - lower shift.  T from audit_intervals.physical_transfer (Arb block elimination), midpoints kept.

fermi(n, e, beta, dps): zero-energy Fermi points from the roots of P(z) = det(z^2 T + z M + T^T) on |z| = 1,
velocities by Hellmann-Feynman, Bloch vectors (gauge: largest component real positive).
Output dict is compatible with d8_fragility rg/apply.load_fermi (k, k_str, v, psi).
"""
import sys, json, time
from pathlib import Path
import mpmath as mp

HERE = Path(__file__).resolve().parent
C = HERE.parents[1]
sys.path.insert(0, str(C / "d8_arbitrary_chirality_20261207"))

_Tcache = {}


def transfer(n, bits=None):
    """T/|T00| as mpmath matrix (at current dps) and |T00| as mpf (lambda^2 g^2 units)."""
    from flint import ctx
    from audit_intervals import physical_transfer
    key = n
    if key not in _Tcache:
        old = ctx.prec
        ctx.prec = bits or (1024 + 160 * n)
        t = physical_transfer(n, 4 ** (n + 4))
        s = abs(t[0, 0])
        rel = max(float((t[i, j] / s).rad() / max(abs((t[i, j] / s).mid()), 1e-300 * 0 + abs((t[i, j] / s).mid())))
                  for i in range(n) for j in range(n)) if True else 0
        Tn = [[(t[i, j] / s).mid().man_exp() for j in range(n)] for i in range(n)]
        _Tcache[key] = (Tn, s.mid().man_exp(), rel)
        ctx.prec = old
    Tn, s, rel = _Tcache[key]
    T = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            T[i, j] = mp.ldexp(mp.mpf(int(Tn[i][j][0])), int(Tn[i][j][1]))
    return T, mp.ldexp(mp.mpf(int(s[0])), int(s[1])), rel


def onsite(n, u, chi):
    M = mp.matrix(n, n)
    for i in range(n):
        M[i, i] = u
        if i + 1 < n:
            M[i, i + 1] = 1j * chi
            M[i + 1, i] = -1j * chi
    return M


def beta_value(beta):
    if beta == "pi/3":
        return mp.pi / 3
    if "/" in str(beta):
        a, b = str(beta).split("/")
        return mp.mpf(int(a)) / int(b)
    return mp.mpf(beta)


def default_dps(n, e):
    return int(80 + 3 * n * n + 1.2 * n * e)


def fermi(n, e, beta="pi/3", dps=None):
    dps = dps or default_dps(n, e)
    mp.mp.dps = dps
    T, absT00, rel = transfer(n)
    u = mp.mpf(10) ** (-e)
    chi = beta_value(beta) * u
    M = onsite(n, u, chi)
    deg = 2 * n
    nodes = [mp.expj(2 * mp.pi * j / (deg + 1)) for j in range(deg + 1)]
    vals = [mp.det(z * z * T + z * M + T.T) for z in nodes]
    coeffs = [sum(vals[j] * nodes[j] ** (-p) for j in range(deg + 1)) / (deg + 1) for p in range(deg + 1)]
    try:
        roots = mp.polyroots(coeffs[::-1], maxsteps=800, extraprec=dps)
    except mp.libmp.NoConvergence:
        roots = mp.polyroots(coeffs[::-1], maxsteps=3000, extraprec=3 * dps)
    pts = []
    tol = mp.mpf(10) ** (-dps // 3)
    for r in roots:
        if abs(abs(r) - 1) < tol:
            k = mp.arg(r)
            H = mp.expj(k) * T + M + T.T * mp.expj(-k)
            E, Q = mp.eighe(H)
            a = min(range(n), key=lambda i: abs(E[i]))
            psi = Q[:, a]
            dH = 1j * mp.expj(k) * T - 1j * mp.expj(-k) * T.T
            v = mp.re((psi.H * dH * psi)[0])
            j = max(range(n), key=lambda i: abs(psi[i]))
            psi = psi * abs(psi[j]) / psi[j]
            pts.append((k, v, psi, abs(E[a])))
    pts.sort(key=lambda p: p[0])
    offc = [r for r in roots if abs(abs(r) - 1) >= tol]
    min_offcircle = min([abs(mp.log(abs(r))) for r in offc]) if offc else None
    return dict(name=f"chiral_n{n}_e{e}_b{str(beta).replace('/', '_')}", n=n, e=e, beta=str(beta), dps=dps,
                abs_T00=mp.nstr(absT00, 8), T_rel_rad=rel,
                u_over_absT00=f"1e-{e}", chi_over_absT00=mp.nstr(chi, 20),
                k=[float(p[0]) for p in pts], k_str=[mp.nstr(p[0], 50) for p in pts],
                v=[float(p[1]) for p in pts], v_str=[mp.nstr(p[1], 12) for p in pts],
                psi=[[[float(mp.re(x)), float(mp.im(x))] for x in p[2]] for p in pts],
                weights=[[float(abs(x) ** 2) for x in p[2]] for p in pts],
                residual_max=float(max([p[3] for p in pts], default=0)),
                n_points=len(pts), F=sum(1 for p in pts if p[1] > 0), F_left=sum(1 for p in pts if p[1] < 0),
                min_offcircle_log_modulus=float(min_offcircle) if min_offcircle is not None else None)


if __name__ == "__main__":
    n, e = int(sys.argv[1]), int(sys.argv[2])
    beta = sys.argv[3] if len(sys.argv) > 3 else "pi/3"
    dps = int(sys.argv[4]) if len(sys.argv) > 4 else None
    t0 = time.time()
    d = fermi(n, e, beta, dps)
    d["runtime_s"] = time.time() - t0
    print(json.dumps({k: d[k] for k in ("name", "n_points", "F", "F_left", "dps", "runtime_s", "residual_max")}))
    print("k", [round(x, 6) for x in d["k"]])
    print("v", d["v_str"])
