"""High-precision witness construction (mpmath), needed at n = 4 where the top harmonic of
det H(k) is ~1e-13 of the entries and binary64 root finding is unreliable.

Leading order (default): blocks are the exact rational centres of
certificates/blocks_leading_n{n}.json, unit u = |T[n-1][0]| (as certify_band.py).
Finite Db (--db): blocks from data/blocks_n{n}_K3_Db{Db}.json (binary64, taken as exact),
including a T_2 (boundary-cell proxy), unit u = max|T_1|; start from a leading witness
(--start witnesses/X.json).

Steps: (1) solve c_0 = c_1 = ... = c_{top-1} = 0 (real parts; the real controls give a real
even det, so these are `top` real equations) for the `--cancel` controls (as many as
equations) by Newton at 60 digits, starting from binary64 least squares (random starts) or
from --start; (2) detune in the --cancel and --detune controls (an imaginary exchange splits
the momentum pair sums) by random search + Nelder-Mead on the smallest pair-sum chord,
keeping exactly 2 top unit-circle roots of z^R det H(z) (mpmath polyroots, no truncation).
Writes witnesses/{name}.json (rational controls, leading) or data/finite_mp_{name}.json.
Usage: python3 witness_mp.py --n 4 --top 3 --cancel mu,hR,kRre --detune kRim --name n4_hR
       python3 witness_mp.py --n 4 --top 3 --cancel mu,hR,kRre --detune kRim --name n4_hR \
              --start witnesses/n4_hR.json --db 3200,800,200,50
[numerical search; the leading witnesses are then certified by certify_band.py]
"""
import argparse, itertools, json, os, time
from fractions import Fraction as F
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
DPS = 60


def mpf(q):
    return mp.mpf(q.numerator) / q.denominator


def load_leading(n):
    b = json.load(open(os.path.join(HERE, "certificates", "blocks_leading_n%d.json" % n)))
    Tc = [[F(x) for x in row] for row in b["T_centre"]]
    Mc = [[F(x) for x in row] for row in b["M_centre"]]
    u = abs(Tc[n - 1][0])
    M = mp.matrix(n, n); T = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            M[i, j] = mpf(Mc[i][j] / u); T[i, j] = mpf(Tc[i][j] / u)
    return M, T, float(u)


def load_finite(n, Db):
    """Middle-cell M, T_1 of the K = 3 segment and, as T_2, the boundary block eps[cell 0, cell 2]
    (at n = 2 it equals the bulk T_2 of K = 4 to three digits, see convergence.py)."""
    d = json.load(open(os.path.join(HERE, "data", "blocks_n%d_K3_Db%g.json" % (n, Db))))
    Mf, Tf = np.array(d["M"]), np.array(d["T"][0])
    T2f = np.array(d["eps"])[0:n, 2 * n:3 * n]
    u = abs(Tf).max()
    M, T, T2 = mp.matrix(n, n), mp.matrix(n, n), mp.matrix(n, n)
    q = lambda x: mpf(F(float(x)) / F(float(u)))
    for i in range(n):
        for j in range(n):
            M[i, j], T[i, j], T2[i, j] = q(Mf[i, j]), q(Tf[i, j]), q(T2f[i, j])
    return M, T, float(u), T2


def profiles_mp(n):
    """Exactly the control profiles of bloch.profiles / certify_band.profile_enclosures."""
    th = mp.pi / (n + 2)
    v2 = [2 * mp.sin((p + 1) * th) ** 2 / (n + 2) for p in range(n + 1)]
    r = [sum(v2[:i + 1]) for i in range(n)]
    Z = lambda: mp.matrix(n, n)
    P = {}
    P["mu"] = mp.eye(n)
    P["hR"] = mp.diag(r)
    P["nWR"] = mp.diag(v2[:n])
    P["nLW"] = mp.diag(v2[1:])
    P["nRW"] = Z(); P["nRW"][n - 1, n - 1] = 1 - v2[n]
    P["nWL"] = Z(); P["nWL"][0, 0] = 1 - v2[0]
    for key, s in (("kR", [r[i] for i in range(n - 1)]), ("kL", [1 - r[i + 1] for i in range(n - 1)])):
        A, B = Z(), Z()
        for i in range(n - 1):
            A[i, i + 1] = A[i + 1, i] = s[i]
            B[i, i + 1] = 1j * s[i]; B[i + 1, i] = -1j * s[i]
        P[key + "re"], P[key + "im"] = A, B
    return P


class Sym:
    def __init__(self, M, T, keys, T2=None):
        self.M, self.T, self.keys, self.T2 = M, T, keys, T2
        self.n = M.rows
        self.P = profiles_mp(self.n)
        # harmonics |j| <= n (<= n-1 when T e_{n-1} = 0), |j| <= 2n with a T_2
        self.R = self.n if T2 is None else 2 * self.n
        self.N = 4 * self.R + 4
        self.ph = [mp.exp(2j * mp.pi * s / self.N) for s in range(self.N)]

    def C(self, x):
        A = self.M.copy()
        for xi, k in zip(x, self.keys):
            A += mp.mpf(xi) * self.P[k]
        return A

    def coeffs(self, x):
        A = self.C(x)
        if self.T2 is None:
            vals = [mp.re(mp.det(A + z * self.T + self.T.T / z)) for z in self.ph]
        else:
            vals = [mp.re(mp.det(A + z * self.T + self.T.T / z + z * z * self.T2 + self.T2.T / (z * z)))
                    for z in self.ph]
        return {j: sum(v * self.ph[(-j * s) % self.N] for s, v in enumerate(vals)) / self.N
                for j in range(-self.R, self.R + 1)}

    def roots(self, x, c=None):
        c = c or self.coeffs(x)
        # strip exactly-absent top harmonics only (|c| below 1e-45 of the largest)
        scale = max(abs(v) for v in c.values())
        R = self.R
        while R > 0 and abs(c[R]) < mp.mpf(10) ** -45 * scale:
            R -= 1
        poly = [c[j] for j in range(R, -R - 1, -1)]
        rts = mp.polyroots(poly, maxsteps=500, extraprec=300)
        return sorted(float(mp.arg(z)) for z in rts if abs(abs(z) - 1) < mp.mpf(10) ** -18)


def pair_gap(ks):
    s = sorted(((a + b) % (2 * np.pi)) for a, b in itertools.combinations_with_replacement(ks, 2))
    g = [s[i + 1] - s[i] for i in range(len(s) - 1)] + [s[0] + 2 * np.pi - s[-1]]
    return 2 * np.sin(min(g) / 2)


def lower(sym, x, top):
    c = sym.coeffs(x)
    return [mp.re(c[j]) for j in range(top)], c


def newton(sym, x0, top, tol=mp.mpf(10) ** -48, it=60):
    x = [mp.mpf(v) for v in x0]
    for _ in range(it):
        g, c = lower(sym, x, top)
        scale = abs(c[top])
        if max(abs(v) for v in g) < tol * max(scale, mp.mpf(10) ** -40):
            return x, c, True
        h = mp.mpf(10) ** -24
        J = mp.matrix(top, len(x))
        for a in range(len(x)):
            xp = list(x); xp[a] += h
            xm = list(x); xm[a] -= h
            gp, _ = lower(sym, xp, top); gm, _ = lower(sym, xm, top)
            for i in range(top):
                J[i, a] = (gp[i] - gm[i]) / (2 * h)
        dx = mp.lu_solve(J, mp.matrix(g))
        x = [x[a] - dx[a] for a in range(len(x))]
    g, c = lower(sym, x, top)
    return x, c, max(abs(v) for v in g) < mp.mpf(10) ** -30 * abs(c[top])


def float_starts(sym, top, tries, seed=0):
    """binary64 least squares on the lower harmonics, scaled by |c_top| (crude; Newton refines)."""
    n, keys = sym.n, sym.keys
    Mf = np.array(sym.M.tolist(), dtype=complex); Tf = np.array(sym.T.tolist(), dtype=complex)
    Pf = {k: np.array(sym.P[k].tolist(), dtype=complex) for k in keys}
    N = 4 * n + 4
    ks = 2 * np.pi * np.arange(N) / N
    def fun(x):
        A = Mf + sum(xi * Pf[k] for xi, k in zip(x, keys))
        f = np.array([np.linalg.det(A + np.exp(1j * k) * Tf + np.exp(-1j * k) * Tf.T).real for k in ks])
        c = np.fft.fft(f) / N
        return np.array([c[j].real for j in range(top)])
    rng = np.random.default_rng(seed)
    out = []
    for t in range(tries):
        x0 = rng.normal(size=len(keys)) * 10 ** rng.uniform(-3, 0.5)
        r = least_squares(fun, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
        if not any(np.allclose(r.x, s, rtol=1e-4, atol=1e-8) for s in out):
            out.append(r.x)
    return out


def detune(sym_full, xstar_full, top, scale, tries, seed=1):
    """x = x* + scale * y; maximise the smallest pair-sum chord keeping 2 top roots."""
    rng = np.random.default_rng(seed)
    want = 2 * top
    def score(y):
        x = [a + scale * mp.mpf(float(b)) for a, b in zip(xstar_full, y)]
        ks = sym_full.roots(x)
        return (pair_gap(ks) if len(ks) == want else 0.0), ks
    best = (0.0, None, None)
    for t in range(tries):
        y = rng.normal(size=len(xstar_full)) * 10 ** rng.uniform(-2, 0.3)
        s, ks = score(y)
        if s > best[0]:
            best = (s, y, ks)
    if best[1] is not None:
        r = minimize(lambda y: -score(y)[0], best[1], method="Nelder-Mead",
                     options=dict(maxiter=1500, xatol=1e-6, fatol=1e-8))
        if -r.fun > best[0]:
            best = (-r.fun, r.x, score(r.x)[1])
    s, y, ks = best
    x = None if y is None else [a + scale * mp.mpf(float(b)) for a, b in zip(xstar_full, y)]
    return s, x, ks


def run(n, top, ckeys, dkeys, M, T, starts, tries, T2=None):
    keys_full = ckeys + [k for k in dkeys if k not in ckeys]
    sym = Sym(M, T, ckeys, T2)
    sym_full = Sym(M, T, keys_full, T2)
    res = []
    for x0 in starts:
        x, c, ok = newton(sym, x0, top)
        if not ok or any(np.allclose([float(v) for v in x], [float(v) for v in r["x_star"]], rtol=1e-8) for r in res):
            continue
        ks0 = sym.roots(x, c)
        # detuning scale: control change that moves the lower harmonics by ~|c_top|
        h = mp.mpf(10) ** -24
        xf = list(x) + [mp.mpf(0)] * (len(keys_full) - len(ckeys))
        cols = []
        for a in range(len(xf)):
            xp = list(xf); xp[a] += h
            cp = sym_full.coeffs(xp); cm = sym_full.coeffs(xf)
            cols.append([float(abs(cp[j] - cm[j]) / h) for j in range(top)])
        jn = max(max(col) for col in cols)
        scale = abs(c[top]) / jn
        gap, xb, kb = detune(sym_full, xf, top, scale, tries)
        r = dict(x_star=[mp.nstr(v, 40) for v in x], c_top_abs=mp.nstr(abs(c[top]), 8),
                 harmonics_abs_at_x_star=[mp.nstr(abs(c[j]), 6) for j in range(sym.R + 1)],
                 roots_at_x_star=len(ks0), detune_scale=float(scale), best_pair_chord=float(gap),
                 x_detuned=None if xb is None else [mp.nstr(v, 40) for v in xb],
                 roots_detuned=kb)
        print(json.dumps({k: v for k, v in r.items() if k not in ("x_star", "x_detuned")}), flush=True)
        res.append(r)
    res.sort(key=lambda r: -r["best_pair_chord"])
    return keys_full, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--top", type=int, required=True)
    ap.add_argument("--cancel", required=True)
    ap.add_argument("--detune", default="kRim")
    ap.add_argument("--name", required=True)
    ap.add_argument("--start", default=None)
    ap.add_argument("--db", default=None)
    ap.add_argument("--starts", type=int, default=60)
    ap.add_argument("--tries", type=int, default=300)
    a = ap.parse_args()
    mp.mp.dps = DPS
    n, top = a.n, a.top
    ckeys, dkeys = a.cancel.split(","), a.detune.split(",") if a.detune else []
    assert len(ckeys) == top, "need as many cancelling controls as equations"
    t0 = time.time()
    if a.db is None:
        M, T, u = load_leading(n)
        starts = float_starts(Sym(M, T, ckeys), top, a.starts)
        print("float starts:", len(starts), flush=True)
        keys_full, res = run(n, top, ckeys, dkeys, M, T, starts, a.tries)
        assert res and res[0]["x_detuned"] is not None, "no witness found"
        best = res[0]
        w = dict(name=a.name, n=n,
                 controls={k: str(F(v)) for k, v in zip(keys_full, best["x_detuned"])},
                 note="leading order (Db^-2); controls in units of u = |T[n-1][0]|; found by witness_mp.py "
                      "(Newton cancellation of c_0..c_%d in %s, then detuning in %s)" % (top - 1, ",".join(ckeys), ",".join(keys_full)))
        json.dump(w, open(os.path.join(HERE, "witnesses", a.name + ".json"), "w"), indent=1)
        json.dump(dict(n=n, top=top, keys=keys_full, results=res, seconds=round(time.time() - t0, 1)),
                  open(os.path.join(HERE, "data", "witness_mp_%s.json" % a.name), "w"), indent=1)
        print("witness written; best pair chord %.4f; %.0f s" % (best["best_pair_chord"], time.time() - t0))
    else:
        w = json.load(open(a.start))
        keys_full = ckeys + [k for k in dkeys if k not in ckeys]
        xw = [F(w["controls"].get(k, "0")) for k in keys_full]
        rows = []
        for Db in [float(s) for s in a.db.split(",")]:
            M, T, u, T2 = load_finite(n, Db)
            symw = Sym(M, T, keys_full, T2)
            cw = symw.coeffs([mpf(q) for q in xw])
            kw = symw.roots([mpf(q) for q in xw], cw)
            _, res = run(n, top, ckeys, dkeys, M, T, [[float(q) for q in xw[:len(ckeys)]]], a.tries, T2)
            row = dict(Db=Db, unit=u, fermi_points_at_leading_witness=len(kw),
                       harmonics_abs_at_leading_witness=[mp.nstr(abs(cw[j]), 6) for j in range(symw.R + 1)],
                       retuned=res)
            rows.append(row)
            print(json.dumps(dict(Db=Db, at_leading_witness=len(kw),
                                  retuned=[(r["roots_at_x_star"], len(r["roots_detuned"] or []), r["best_pair_chord"]) for r in res])), flush=True)
        json.dump(dict(n=n, top=top, keys=keys_full, witness=w, rows=rows, seconds=round(time.time() - t0, 1)),
                  open(os.path.join(HERE, "data", "finite_mp_%s.json" % a.name), "w"), indent=1)


if __name__ == "__main__":
    main()
