"""Rigorous enclosures of the leading (Db^-2) bulk blocks M_gen and T_1.

Leading coefficient (wallseg.py, mode 'leading', hard-walled segment of K = 3 cells):
    h_ab = - sum_mid  Y_{mid<-a}^T A^-1 Y_{mid<-b},   Y = signed conversion of u,
    u = A^-1 s,  s = one hop out of the port words divided by their penalty count,
    A = A_int + gamma 1,   A_int integer (hops -1, diagonal 2 Delta + D #LC),
    gamma = -E0 = 2 K cos(pi/(n+2)) irrational.
A is symmetric and strictly diagonally dominant with margin m > 0, so
||A^-1||_inf <= 1/m (Varah).  Every solve is done in binary64, refined twice with
residuals computed exactly in rational arithmetic, and enclosed by
    |x - x~|_inf <= (||b~ - (A_int + g~) x~||_inf + |gamma - g~| ||x~||_inf + rho_b) / m.
The clock amplitudes v_p and gamma enter through rational enclosures of width < 1e-55
(mpmath interval arithmetic).  Dot products are exact rationals.  Output: centres
(as exact fractions) and radii of every entry of M = eps[cell 1, cell 1] and
T_1 = eps[cell 1, cell 2] in units of the absolute energy lambda^2 g^2 / Db^2.
Entries that receive no contribution at all are exact zeros (radius 0).
Usage: python3 certify_blocks.py n        (writes certificates/blocks_leading_n{n}.json)
"""
import json, os, sys, time
from fractions import Fraction as F
import numpy as np
import mpmath as mp
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from wallseg import Segment

HERE = os.path.dirname(os.path.abspath(__file__))
mp.iv.dps = 70


def iv2frac(x):
    def raw(r):
        sign, man, exp, bc = r
        v = F(int(man)) * (F(2) ** int(exp)) if exp >= 0 else F(int(man), 2 ** (-int(exp)))
        return -v if sign else v
    return raw(x._mpi_[0]), raw(x._mpi_[1])


def centre_radius(x):
    lo, hi = iv2frac(x)
    return (lo + hi) / 2, (hi - lo) / 2


class ExactLeading:
    def __init__(self, n, K=3):
        self.n, self.K = n, K
        seg = Segment(n, K, "hard", "leading")
        self.seg = seg
        N = seg.N
        # integer part of A
        hops = seg.hops.tocsr()
        assert np.all(hops.data == -1)          # no merged duplicate moves: unit hops only
        self.rows = [[(int(j), int(a)) for j, a in zip(hops.indices[hops.indptr[i]:hops.indptr[i + 1]],
                                                     hops.data[hops.indptr[i]:hops.indptr[i + 1]])] for i in range(N)]
        self.dint = [int(round(seg.base[i] + seg.E0)) for i in range(N)]   # 2 Delta + D #LC
        assert all(abs(self.dint[i] - (seg.base[i] + seg.E0)) < 1e-9 for i in range(N))
        th = mp.iv.pi / (n + 2)
        gam = 2 * K * mp.iv.cos(th)
        self.g, self.dg = centre_radius(gam)
        glo = self.g - self.dg
        deg = [len(r) for r in self.rows]
        self.margin = min(F(self.dint[i]) + glo - deg[i] for i in range(N))
        assert self.margin > 0
        self.lu = spl.splu(sp.csc_matrix(seg.hops + sp.diags(np.array(self.dint, float) + float(self.g))))
        # exact sources: amp(port word) / penalty, amp = prod v_p
        v = [mp.iv.sqrt(mp.iv.mpf(2) / (n + 2)) * mp.iv.sin((p + 1) * th) for p in range(n + 1)]
        cuts = seg.portcuts
        src = [[F(0)] * len(cuts) for _ in range(N)]
        rad = F(0)
        from wallseg import penalty
        for w, lst in seg.seed.items():
            i = seg.index[w]
            for pw, a, c in lst:
                ps = seg.port_clock[pw]
                amp = mp.iv.mpf(1)
                for p in ps:
                    amp = amp * v[p]
                amp = amp / penalty(pw)
                cen, r = centre_radius(amp)
                src[i][cuts.index(c)] += cen
                rad += r                          # crude: total radius bounds every entry
        self.src = src
        self.src_rad = rad
        t = time.time()
        self.Xc, self.Xc_rad = [], []
        for j in range(len(cuts)):
            x, r = self.solve([src[i][j] for i in range(N)], rad)
            self.Xc.append(x); self.Xc_rad.append(r)
        self.t_src = time.time() - t

    def matvec(self, x):
        g = self.g
        assert all(type(z) is F for z in x[:5])
        return [sum((a * x[j] for j, a in self.rows[i]), F(0)) + (self.dint[i] + g) * x[i]
                for i in range(len(x))]

    def solve(self, b, rho_b):
        """Enclosure (x~ exact fractions, radius in inf-norm) of A^-1 b, |b - b~|_inf <= rho_b."""
        bf = np.array([float(z) for z in b])
        x = [F(float(z)) for z in self.lu.solve(bf)]
        for it in range(2):
            Ax = self.matvec(x)
            r = [bi - ai for bi, ai in zip(b, Ax)]
            dx = self.lu.solve(np.array([float(z) for z in r]))
            x = [xi + F(float(d)) for xi, d in zip(x, dx)]
        Ax = self.matvec(x)
        rn = max(abs(bi - ai) for bi, ai in zip(b, Ax))
        xn = max(abs(z) for z in x)
        return x, (rn + self.dg * xn + rho_b) / self.margin

    # -------- payload algebra on exact vectors (mirrors wallseg.Segment.Y) --------
    def Xp(self, payload, sig):
        key = (frozenset(payload), sig)
        if not hasattr(self, "_xp"):
            self._xp = {}
        if key not in self._xp:
            self._xp[key] = self._Xp(payload, sig)
        return self._xp[key]

    def _Xp(self, payload, sig):
        cuts = self.seg.portcuts
        coef = [(-1) ** sum(1 for b in payload if b < c) for c in cuts]
        N = self.seg.N
        x = [sum((cf * self.Xc[j][i] for j, cf in enumerate(coef)), F(0)) for i in range(N)]
        if sig == "AB":
            x = [-z for z in x]
        return x, sum(self.Xc_rad)

    def Y(self, payload, mid, sigm):
        seg = self.seg
        f = (set(payload) ^ set(mid)).pop()
        N = seg.N
        y = [F(0)] * N
        rad = F(0)
        for sig in ("AB", "BA"):
            xs = None
            for s in (0, 1):
                sig2 = list(sig); sig2[s] = "B" if sig[s] == "A" else "A"; sig2 = "".join(sig2)
                if sig2 != sigm:
                    continue
                if sig[s] == "A" and not (f in payload and f not in mid):
                    continue
                if sig[s] == "B" and not (f not in payload and f in mid):
                    continue
                mask = seg.conv[:, s] & (seg.cut[:, s] - 1 == f)
                if not mask.any():
                    continue
                if xs is None:
                    xs, xr = self.Xp(payload, sig)
                sgn = seg.gauge(mid, sigm) * seg.gauge(payload, sig)
                for i in np.nonzero(mask)[0]:
                    y[i] += int(sgn[i]) * xs[i]
                rad += xr
        return y, rad

    def entries(self, bras, kets):
        """Enclosures of -sum_mid Y(bra)^T A^-1 Y(ket)."""
        seg = self.seg
        cen = {}; rad = {}
        mids = {}
        for j, p in enumerate(kets):
            for m in seg.mids(p):
                mids.setdefault(m, [[], []])[1].append(j)
        for i, p in enumerate(bras):
            for m in seg.mids(p):
                if m in mids:
                    mids[m][0].append(i)
        for i in range(len(bras)):
            for j in range(len(kets)):
                cen[i, j] = F(0); rad[i, j] = F(0)
        for (m, sigm), (bi, kj) in mids.items():
            if not bi or not kj:
                continue
            Yb = {i: self.Y(bras[i], m, sigm) for i in bi}
            for j in kj:
                yk, ryk = self.Y(kets[j], m, sigm)
                if not any(yk) and ryk == 0:
                    continue
                z, rz = self.solve(yk, ryk)
                z1 = sum(abs(t) for t in z)
                for i in bi:
                    yb, ryb = Yb[i]
                    if not any(yb) and not any(yk):
                        continue
                    cen[i, j] -= sum((a * b for a, b in zip(yb, z) if a), F(0))
                    yb1 = sum(abs(t) for t in yb)
                    rad[i, j] += yb1 * rz + ryb * z1 + len(z) * ryb * rz
        return cen, rad


def main(n):
    t0 = time.time()
    E = ExactLeading(n)
    seg = E.seg
    c1 = list(range(n, 2 * n)); c2 = list(range(2 * n, 3 * n))
    one = [frozenset([a]) for a in c1 + c2]
    cen, rad = E.entries(one, one)
    vc, vr = E.entries([frozenset()], [frozenset()])
    e0, e0r = vc[0, 0], vr[0, 0]
    M = [[None] * n for _ in range(n)]
    T = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            mc, mr = cen[i, j], rad[i, j]
            if i == j:
                mc, mr = mc - e0, mr + e0r
            M[i][j] = (mc, mr)
            T[i][j] = (cen[i, n + j], rad[i, n + j])
    maxrel = max(float(r / abs(c)) for row in M + T for c, r in row if c != 0)
    zeros = [[i, j] for i in range(n) for j in range(n) if T[i][j][0] == 0]
    out = dict(n=n, K=3, P_states=seg.N, margin=str(E.margin), gamma=str(E.g), gamma_radius=float(E.dg),
               units="lambda^2 g^2 / Db^2 (leading coefficient)",
               M_centre=[[str(c) for c, r in row] for row in M], M_radius=[[float(r) for c, r in row] for row in M],
               T_centre=[[str(c) for c, r in row] for row in T], T_radius=[[float(r) for c, r in row] for row in T],
               M_float=[[float(c) for c, r in row] for row in M], T_float=[[float(c) for c, r in row] for row in T],
               T_exact_zero_entries=zeros, max_relative_radius=maxrel,
               T_last_column_exactly_zero=all(T[i][n - 1][0] == 0 and T[i][n - 1][1] == 0 for i in range(n)),
               seconds=round(time.time() - t0, 1))
    os.makedirs(os.path.join(HERE, "certificates"), exist_ok=True)
    json.dump(out, open(os.path.join(HERE, "certificates", "blocks_leading_n%d.json" % n), "w"), indent=1)
    print({k: out[k] for k in ("n", "P_states", "margin", "max_relative_radius", "T_last_column_exactly_zero", "seconds")})
    # compare with the floating computation
    from bloch import blocks
    Mf, Tf = blocks(n)
    print("max |float - certified centre| / max|T|:",
          max(abs(Mf[i, j] - float(M[i][j][0])) for i in range(n) for j in range(n)) / abs(Tf[0]).max(),
          max(abs(Tf[0][i, j] - float(T[i][j][0])) for i in range(n) for j in range(n)) / abs(Tf[0]).max())


if __name__ == "__main__":
    for a in sys.argv[1:]:
        main(int(a))
