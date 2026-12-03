"""Certificate for the leading-order Fermi points of the periodic head-wall chain.

Input: certificates/blocks_leading_n{n}.json (rigorous enclosures of M_gen and T_1,
certify_blocks.py) and a rational weak background (controls of bloch.py, in units of
u = |T_c[n-1][0]|, the centre of the largest transfer entry).
H(k) = M_gen + M_ctrl + e^{ik} T + e^{-ik} T^T.

Certified statements (exact rationals plus rigorous enclosures only):
 (D) T has an identically zero last column (exact zeros, no contribution exists), so
     z^{n-1} det H(z) has degree <= 2(n-1) for every matrix in the enclosure box.
 (Z) det H changes sign on m disjoint rational brackets in t = tan(k/2), with
     |det| at every bracket end above the uniform error bound of the box.  For m = 2(n-1)
     (D) alone already implies that these are all the zeros and that all are simple.
 (S) all (2m+1 choose 2) unordered pair sums k_a + k_b (doubles included) are distinct
     mod 2 pi, with a certified lower bound on the smallest gap.
Exact count for any target m (witness field "points", default 2(n-1)):
 (X) with R = n-1 and t = tan(k/2), P(t) = (1 + t^2)^R Re det H_centre is an exact rational
     polynomial of degree <= 2R (interpolated at 2R+1 rational points, checked at two more).
     Every true det differs from Re det H_centre by at most err for all k, so on each arc
     between brackets (including the arc through k = pi) the true det has no zero once
     P - err (1+t^2)^R and P + err (1+t^2)^R have no real root there and the same sign
     (Sturm sequences in exact arithmetic; signs at t = +-infinity from leading terms).
 (M) inside each bracket the true det is strictly monotone in k: by Bernstein's inequality
     |d/dk (det_true - Re det_centre)| <= R err, and d/dk Re det_centre = Q / (2 (1+t^2)^R)
     with Q = P' (1 + t^2) - 2 R t P, so it suffices that Q -+ 2 R err (1+t^2)^R have no
     root in the bracket and the same sign.
 (Z)+(X)+(M): the true det has exactly m zeros on the circle, one in each bracket, all simple.
Usage: python3 certify_band.py witness.json
"""
import json, os, sys, time
from fractions import Fraction as F
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "small_d_unbounded_20261130"))
from certify import C, cdet, iv_endpoints, to_frac, sqrt_upper, _ivtan_half   # Nov 30 helpers


# As certify.k_lower / k_upper, but valid on |k| < 3.14 < pi (tan(k/2) increasing there),
# since some witnesses have a Fermi point with 3 < |k| < pi.
def k_lower(t):
    """A rational kl with 2 atan(t) >= kl, verified through interval sin/cos."""
    mp.mp.dps = 70
    kf = to_frac(2 * mp.atan(mp.mpf(t.numerator) / t.denominator) - mp.mpf(10) ** -45, 50)
    assert F(-314, 100) < kf < F(314, 100) and iv_endpoints(_ivtan_half(kf))[1] <= t
    return kf


def k_upper(t):
    mp.mp.dps = 70
    kf = to_frac(2 * mp.atan(mp.mpf(t.numerator) / t.denominator) + mp.mpf(10) ** -45, 50)
    assert F(-314, 100) < kf < F(314, 100) and iv_endpoints(_ivtan_half(kf))[0] >= t
    return kf


def profile_enclosures(n, dps=80):
    """Rational centre and radius of each control profile entry (bloch.profiles, exact form)."""
    mp.iv.dps = dps
    th = mp.iv.pi / (n + 2)
    v2 = [mp.iv.mpf(2) / (n + 2) * mp.iv.sin((p + 1) * th) ** 2 for p in range(n + 1)]
    r, acc = [], mp.iv.mpf(0)
    for p in range(n):
        acc = acc + v2[p]
        r.append(acc)
    def cr(x):
        lo, hi = iv_endpoints(x)
        return (lo + hi) / 2, (hi - lo) / 2
    one = (F(1), F(0))
    prof = {}
    def diag(vals):
        return {(i, i): vals[i] for i in range(n)}
    prof["mu"] = diag([one] * n)
    prof["hR"] = diag([cr(x) for x in r])
    prof["nWR"] = diag([cr(v2[i]) for i in range(n)])
    prof["nLW"] = diag([cr(v2[i + 1]) for i in range(n)])
    prof["nRW"] = {(n - 1, n - 1): cr(1 - v2[n])}
    prof["nWL"] = {(0, 0): cr(1 - v2[0])}
    sR = [cr(r[i]) for i in range(n - 1)]
    sL = [cr(1 - r[i + 1]) for i in range(n - 1)]
    # (value, radius, phase) with phase 1 (symmetric real) or 1j (antisymmetric imaginary)
    prof["kRre"] = {(i, i + 1): sR[i] for i in range(n - 1)}
    prof["kRim"] = {(i, i + 1): sR[i] for i in range(n - 1)}
    prof["kLre"] = {(i, i + 1): sL[i] for i in range(n - 1)}
    prof["kLim"] = {(i, i + 1): sL[i] for i in range(n - 1)}
    return prof


class Band:
    def __init__(self, n, controls, blocks):
        self.n = n
        Tc = [[F(x) for x in row] for row in blocks["T_centre"]]
        Mc = [[F(x) for x in row] for row in blocks["M_centre"]]
        u = abs(Tc[n - 1][0])
        assert u > 0 and all(abs(Tc[i][j]) <= u for i in range(n) for j in range(n))
        self.u = u
        self.T = [[x / u for x in row] for row in Tc]
        Trad = [[F(x) / u for x in row] for row in blocks["T_radius"]]
        Mrad = [[F(x) / u for x in row] for row in blocks["M_radius"]]
        self.zero_column = all(Tc[i][n - 1] == 0 and Trad[i][n - 1] == 0 for i in range(n))
        prof = profile_enclosures(n)
        A = [[C(Mc[i][j] / u) for j in range(n)] for i in range(n)]
        Erad = [[Mrad[i][j] for j in range(n)] for i in range(n)]
        for key, val in controls.items():
            x = F(val)
            for (i, j), (c, r) in prof[key].items():
                if key.endswith("im"):
                    A[i][j] = A[i][j] + C(F(0), x * c)
                    A[j][i] = A[j][i] + C(F(0), -x * c)
                    Erad[i][j] += abs(x) * r; Erad[j][i] += abs(x) * r
                elif key.endswith("re"):
                    A[i][j] = A[i][j] + C(x * c)
                    A[j][i] = A[j][i] + C(x * c)
                    Erad[i][j] += abs(x) * r; Erad[j][i] += abs(x) * r
                else:
                    A[i][j] = A[i][j] + C(x * c)
                    Erad[i][j] += abs(x) * r
        self.M = A
        # uniform (in k) Frobenius bounds
        e2 = sum(Erad[i][j] ** 2 for i in range(n) for j in range(n))
        t2 = sum(Trad[i][j] ** 2 for i in range(n) for j in range(n))
        e = (sqrt_upper(e2) if e2 else F(0)) + 2 * (sqrt_upper(t2) if t2 else F(0))
        m2 = sum(A[i][j].re ** 2 + A[i][j].im ** 2 for i in range(n) for j in range(n))
        tt = sum(self.T[i][j] ** 2 for i in range(n) for j in range(n))
        B = sqrt_upper(m2) + 2 * sqrt_upper(tt)
        self.err = n * e * (B + e) ** (n - 1)
        self.e = e

    def H(self, t):
        n = self.n
        den = 1 + t * t
        z = C((1 - t * t) / den, 2 * t / den); zb = z.conj()
        return [[self.M[i][j] + z * C(self.T[i][j]) + zb * C(self.T[j][i]) for j in range(n)] for i in range(n)]

    def det(self, t):
        d = cdet(self.H(t))
        return d.re

    def approx_roots(self, dps=80):
        mp.mp.dps = dps
        n = self.n
        Rr = n - 1
        Np = 4 * n + 4
        f = lambda x: mp.mpf(x.numerator) / x.denominator
        Mm = mp.matrix(n, n); Tm = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                Mm[i, j] = mp.mpc(f(self.M[i][j].re), f(self.M[i][j].im)); Tm[i, j] = f(self.T[i][j])
        vals = []
        for s in range(Np):
            k = 2 * mp.pi * s / Np
            Hk = Mm + mp.exp(1j * k) * Tm + mp.exp(-1j * k) * Tm.T
            vals.append(mp.re(mp.det(Hk)))
        c = {j: sum(vals[s] * mp.exp(-2j * mp.pi * j * s / Np) for s in range(Np)) / Np for j in range(-n, n + 1)}
        poly = [c[j] for j in range(Rr, -Rr - 1, -1)]          # z^{Rr} f(z), highest power first
        rts = mp.polyroots(poly, maxsteps=400, extraprec=400)
        on = sorted(mp.arg(z) for z in rts if abs(abs(z) - 1) < mp.mpf(10) ** (-dps // 3))
        return on, c, Mm, Tm


# ---------- exact polynomial tools (Fractions; coefficient lists, lowest degree first) ----------
def p_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def p_add(p, q):
    m = max(len(p), len(q))
    return p_trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(m)])


def p_scale(p, s):
    return p_trim([s * c for c in p])


def p_mul(p, q):
    if not p or not q:
        return []
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return p_trim(out)


def p_der(p):
    return p_trim([i * p[i] for i in range(1, len(p))])


def p_rem(p, q):
    p = p_trim(p)
    while p and len(p) >= len(q):
        f = p[-1] / q[-1]
        s = len(p) - len(q)
        for i in range(len(q)):
            p[s + i] -= f * q[i]
        assert p[-1] == 0
        p = p_trim(p[:-1])
    return p


def p_eval(p, x):
    v = F(0)
    for c in reversed(p):
        v = v * x + c
    return v


def sturm(p):
    seq = [p_trim(p), p_der(p)]
    while seq[-1]:
        r = p_rem(seq[-2], seq[-1])
        if not r:
            break
        seq.append(p_scale(r, F(-1)))
    return [s for s in seq if s]


def variations(signs):
    s = [x for x in signs if x != 0]
    return sum(1 for a, b in zip(s, s[1:]) if a * b < 0)


def sgn(x):
    return (x > 0) - (x < 0)


def sign_at(p, x):
    """Sign of p at a rational x or at +-infinity ('+inf', '-inf')."""
    if x == "+inf":
        return sgn(p[-1])
    if x == "-inf":
        return sgn(p[-1]) * (-1) ** (len(p) - 1)
    return sgn(p_eval(p, x))


def no_root_same_sign(p_lo, p_hi, a, b):
    """True iff p_lo and p_hi have no real root in [a, b] (a, b rational or +-inf) and share one sign."""
    out = []
    for p in (p_lo, p_hi):
        if not p:
            return False
        sa, sb = sign_at(p, a), sign_at(p, b)
        if sa == 0 or sb == 0:
            return False
        S = sturm(p)
        if variations([sign_at(s, a) for s in S]) - variations([sign_at(s, b) for s in S]) != 0:
            return False
        out.append(sa)
    return out[0] == out[1]


def exact_polynomial(band):
    """P(t) = (1 + t^2)^R Re det H_centre(t), R = n - 1, by exact interpolation."""
    R = band.n - 1
    pts = [F(i, 3) for i in range(-R - 1, R + 3)]           # 2R + 4 points: 2R + 1 to fit, rest to check
    vals = [(1 + t * t) ** R * band.det(t) for t in pts]
    fit, chk = pts[:2 * R + 1], list(range(2 * R + 1, len(pts)))
    P = []
    for i, ti in enumerate(fit):                            # Lagrange interpolation
        L, den = [F(1)], F(1)
        for j, tj in enumerate(fit):
            if j != i:
                L = p_mul(L, [-tj, F(1)]); den *= ti - tj
        P = p_add(P, p_scale(L, vals[i] / den))
    ok = all(p_eval(P, pts[c]) == vals[c] for c in chk) and len(P) <= 2 * R + 1
    return P, ok


def exact_count_checks(band, brackets):
    """(X) no zero of the true det outside the brackets; (M) strict monotonicity inside each."""
    R = band.n - 1
    P, fit_ok = exact_polynomial(band)
    W = [F(1)]
    for _ in range(R):
        W = p_mul(W, [F(1), F(0), F(1)])                     # (1 + t^2)^R
    e = band.err
    lo, hi = p_add(P, p_scale(W, -e)), p_add(P, p_scale(W, e))
    arcs = [(brackets[i][1], brackets[i + 1][0]) for i in range(len(brackets) - 1)]
    X = fit_ok and all(no_root_same_sign(lo, hi, a, b) for a, b in arcs)
    # the arc through k = pi: (t_last, +inf) and (-inf, t_first), joined at infinity
    X = X and no_root_same_sign(lo, hi, brackets[-1][1], "+inf") and no_root_same_sign(lo, hi, "-inf", brackets[0][0])
    X = X and sgn(lo[-1]) == sgn(hi[-1]) and len(lo) == len(hi) == 2 * R + 1 if X else False
    Q = p_add(p_mul(p_der(P), [F(1), F(0), F(1)]), p_scale(p_mul([F(0), F(1)], P), F(-2 * R)))
    Qlo, Qhi = p_add(Q, p_scale(W, -2 * R * e)), p_add(Q, p_scale(W, 2 * R * e))
    Mono = all(no_root_same_sign(Qlo, Qhi, tl, tr) for tl, tr, dl, dr in brackets)
    return dict(X_polynomial_fit_exact=fit_ok, X_no_zero_outside_brackets=bool(X),
                M_strictly_monotone_in_each_bracket=bool(Mono),
                P_degree=len(P) - 1)


def certify(n, controls, blocks, verbose=True, points=None):
    t0 = time.time()
    band = Band(n, controls, blocks)
    cert = dict(n=n, controls_in_units_of_u={k: str(F(v)) for k, v in controls.items()},
                u_absolute=str(band.u), D_last_column_of_T_exactly_zero=band.zero_column,
                det_error_bound=float(band.err), entry_error_frobenius=float(band.e))
    ks, c, Mm, Tm = band.approx_roots()
    cert["approx_roots"] = [mp.nstr(k, 20) for k in ks]
    cert["fourier_abs"] = [mp.nstr(abs(c[j]), 6) for j in range(0, n + 1)]
    m2 = points or 2 * (n - 1)
    cert["points_target"] = m2
    ok = band.zero_column and len(ks) == m2
    brackets = []
    if ok:
        gaps = [ks[i + 1] - ks[i] for i in range(len(ks) - 1)] + [ks[0] + 2 * mp.pi - ks[-1]]
        eta = min(gaps) / 8
        for k in ks:
            assert abs(abs(k) - mp.pi) > 2 * eta
            tl = to_frac(mp.tan((k - eta) / 2)); tr = to_frac(mp.tan((k + eta) / 2))
            dl, dr = band.det(tl), band.det(tr)
            if not (dl * dr < 0 and abs(dl) > band.err and abs(dr) > band.err):
                ok = False
            brackets.append([tl, tr, dl, dr])
        for i in range(len(brackets) - 1):
            if not brackets[i][1] < brackets[i + 1][0]:
                ok = False
    cert["Z_sign_change_in_each_of_m_disjoint_brackets"] = bool(ok)
    if ok:
        cert["min_abs_det_at_bracket_ends"] = float(min(min(abs(b[2]), abs(b[3])) for b in brackets))
        # refine brackets for the pair sums
        sums = sorted(mp.fmod(ks[a] + ks[b] + 4 * mp.pi, 2 * mp.pi) for a in range(m2) for b in range(a, m2))
        sg = [sums[i + 1] - sums[i] for i in range(len(sums) - 1)] + [sums[0] + 2 * mp.pi - sums[-1]]
        target = min(sg) / 40
        for br in brackets:
            tl, tr, dl, dr = br
            while True:
                mp.mp.dps = 60
                width = 2 * (mp.atan(mp.mpf(tr.numerator) / tr.denominator) - mp.atan(mp.mpf(tl.numerator) / tl.denominator))
                if width < target:
                    break
                tm = ((tl + tr) / 2).limit_denominator(10 ** 60)
                if not (tl < tm < tr):
                    tm = (tl + tr) / 2
                dm = band.det(tm)
                if abs(dm) <= band.err:
                    tm = (tl + 3 * tr) / 4; dm = band.det(tm)
                assert abs(dm) > band.err
                if dl * dm < 0:
                    tr, dr = tm, dm
                else:
                    tl, dl = tm, dm
            br[:] = [tl, tr, dl, dr]
        cert.update(exact_count_checks(band, brackets))
        kiv = [(k_lower(tl), k_upper(tr)) for tl, tr, dl, dr in brackets]
        mp.iv.dps = 80
        tp_lo, tp_hi = iv_endpoints(2 * mp.iv.pi)
        items = []
        sep = True
        for a in range(m2):
            for b in range(a, m2):
                lo, hi = kiv[a][0] + kiv[b][0], kiv[a][1] + kiv[b][1]
                if hi < 0:
                    lo, hi = lo + tp_lo, hi + tp_hi
                elif lo < 0:
                    sep = False
                items.append((lo, hi))
        items.sort()
        gap = min([items[i + 1][0] - items[i][1] for i in range(len(items) - 1)] + [items[0][0] + tp_lo - items[-1][1]])
        sep = sep and gap > 0 and items[-1][1] < tp_lo
        cert["S_all_pair_sums_distinct"] = bool(sep)
        mp.mp.dps = 30
        g = mp.mpf(gap.numerator) / gap.denominator
        cert["S_min_pair_sum_gap_lower_bound"] = mp.nstr(g, 8)
        cert["S_min_pair_chord_lower_bound"] = mp.nstr(2 * mp.sin(g / 2) * (1 - mp.mpf(10) ** -20), 8)
        cert["root_brackets_t"] = [[str(tl), str(tr)] for tl, tr, dl, dr in brackets]
        cert["root_enclosures_k"] = [["%.18f" % float(a), "%.18f" % float(b)] for a, b in kiv]
        # numerical slopes of the band through each zero (units u per unit cell momentum)
        mp.mp.dps = 60
        slopes = []
        for k in ks:
            Hk = Mm + mp.exp(1j * k) * Tm + mp.exp(-1j * k) * Tm.T
            E, V = mp.eigh(Hk)
            idx = min(range(n), key=lambda a: abs(E[a]))
            v = V[:, idx]
            dH = 1j * mp.exp(1j * k) * Tm - 1j * mp.exp(-1j * k) * Tm.T
            slopes.append(mp.re((v.H * dH * v)[0, 0]))
        cert["numerical_slopes_in_u"] = [mp.nstr(s, 6) for s in slopes]
        # net spectral flow F = n_-(H(0)) - n_-(H(pi))  [numerical]
        nneg = []
        for k in (mp.mpf(0), mp.pi):
            Hk = Mm + mp.exp(1j * k) * Tm + mp.exp(-1j * k) * Tm.T
            E, _ = mp.eigh(Hk)
            nneg.append(sum(1 for x in E if x < 0))
        cert["numerical_flow_F"] = nneg[0] - nneg[1]
    cert["pass"] = bool(ok and cert.get("S_all_pair_sums_distinct", False)
                        and cert.get("X_no_zero_outside_brackets", False)
                        and cert.get("M_strictly_monotone_in_each_bracket", False))
    cert["seconds"] = round(time.time() - t0, 1)
    if verbose:
        print({k: cert[k] for k in cert if k not in ("root_brackets_t", "root_enclosures_k")})
    return cert


if __name__ == "__main__":
    w = json.load(open(sys.argv[1]))
    n = w["n"]
    blocks = json.load(open(os.path.join(HERE, "certificates", "blocks_leading_n%d.json" % n)))
    cert = certify(n, w["controls"], blocks, points=w.get("points"))
    out = os.path.join(HERE, "certificates", "band_%s.json" % w["name"])
    json.dump(dict(witness=w, **cert), open(out, "w"), indent=1)
