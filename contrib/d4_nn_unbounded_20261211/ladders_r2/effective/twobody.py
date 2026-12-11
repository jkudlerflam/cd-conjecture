"""Two-body scattering lengths of the leading ladder label models (any m), from Q=0 two-particle spectra on large rings.

Claude Opus 5.5 for Sal Pace, 2026-12-11.

Dilute-gas logic [heuristic, standard strong-coupling 1D gas]: at density rho -> 0 every pair is impenetrable at
low energy; the gas energy is that of free particles in an excluded length L - sum_pairs a_pair, so the label
(residue) degrees of freedom of N particles form a nearest-neighbour chain in particle order with
    h(a,b) = g * a_pair,   a_pair = a_like                         (a = b)
                           = (a_e + a_o)/2 + (a_e - a_o)/2 * SWAP   (a != b, residue difference delta = b - a)
with g > 0 (~ rho^3). Here a_e/a_o are the even/odd (label-symmetric/antisymmetric) scattering lengths of an
unlike pair. Mapping to H = sum [ -J SWAP_unlike + V delta_like ]:  J = g(a_o - a_e)/2,  V = g(a_like - (a_e+a_o)/2).
For m = 2 this is XXZ with Delta = V/J: a_like < a_e -> demix (ferro / phase separation); a_e < a_like < a_o ->
critical mixed liquid; a_like = a_o -> SU(m) Sutherland point (inversion-parity gauge, boundary twists only);
a_like > a_o -> label crystal (Neel-like).

Extraction on a ring of L rungs (relative coordinate on a ring of length L, one defect):
   even (ground) level:  p = pi/(L - 2 a_e),  odd (first excited Q=0 level): p = 2 pi/(L - 2 a_o),
   like (bosons, even only): p = pi/(L - 2 a_like);   E - 2 eps_min = 2 [eps(p) - eps_min],
using the exact lower-band dispersion eps(p) = 2t(1 - cos(m p)) - |tau| of one particle (hop m, rung hop tau).
For a like pair at the ferromagnetic threshold E - 2 eps_min = 0 and a_like = -infinity.
"""
import numpy as np
from scipy.sparse.linalg import eigsh
from scipy import sparse
from lad import params


class TwoBody:
    def __init__(self, m, kappa=None, tau=1.0, C=None, lam_like=0.0, lam_un=0.0, un_maxg=None, U=None, F=None, t=None,
                 W=0.0, Vp=0.0, Vm=0.0, X=0.0, Cdir=None):
        p = params(m, kappa)
        self.m = m
        self.t = p['t'] if t is None else t
        self.F = set(p['F'] if F is None else F)
        self.U = p['U'] if U is None else np.asarray(U, float)
        self.tau = tau
        self.Cd = {}
        for d, v in enumerate(C if C is not None else []):
            self.Cd[d] = self.Cd.get(d, 0) + v
            if d: self.Cd[-d] = self.Cd.get(-d, 0) + v
        for d, v in list((Cdir or {}).items()) + [(0, W), (1, Vp), (-1, Vm)]:
            self.Cd[d] = self.Cd.get(d, 0) + v
        self.X = X
        self.lam_like, self.lam_un = lam_like, lam_un
        self.un_maxg = 2 * m if un_maxg is None else un_maxg

    # configuration = ((x1,l1),(x2,l2)) on ring L
    def ok(self, cfg, L):
        (x1, l1), (x2, l2) = cfg
        if l1 == l2:
            d = (x2 - x1) % L
            if d == 0 or d in self.F or (L - d) in self.F:
                return False
        return True

    def legpair(self, d, L):
        """energy of two particles on the same leg with gaps d and L-d (two consecutive gaps on the ring)."""
        e = 0.0
        for g in (d, L - d):
            if g < len(self.U): e += self.U[g]
            if g == self.m: e += self.lam_like
            elif g < self.un_maxg and g % self.m: e += self.lam_un
        return e

    def diag(self, cfg, L):
        (x1, l1), (x2, l2) = cfg
        e = 0.0
        if l1 == l2:
            e += self.legpair((x2 - x1) % L, L)
        else:
            xa, xb = (x1, x2) if l1 == 0 else (x2, x1)
            d = (xb - xa) % L
            if d > L // 2: d -= L
            e += self.Cd.get(d, 0.0)
        # Laplacian degree: allowed hops by +-m
        for i in range(2):
            for s in (1, -1):
                if self.ok(self.move(cfg, i, s * self.m, L), L):
                    e += self.t
        return e

    @staticmethod
    def move(cfg, i, dx, L, dl=0):
        c = list(cfg)
        x, l = c[i]
        c[i] = ((x + dx) % L, l ^ dl)
        return tuple(c)

    def canon(self, cfg, L, identical):
        """translate by multiple of m so that particle 1 (or the smaller choice for identical) sits at x=0."""
        m = self.m
        cands = []
        orders = [(0, 1), (1, 0)] if identical else [(0, 1)]
        for i, j in orders:
            (xi, li), (xj, lj) = cfg[i], cfg[j]
            if xi % m: continue
            cands.append(((0, li), ((xj - xi) % L, lj)))
        return min(cands)

    def spectrum(self, L, delta, k=3, wall=None):
        """wall: exclude relative coordinates r = x2 - x1 in [wall, wall+m) (Dirichlet wall; unlike pairs only)."""
        m = self.m
        assert L % m == 0
        identical = (delta == 0)
        states = set()
        for l1 in range(2):
            for x2 in range(L):
                if x2 % m != delta: continue
                for l2 in range(2):
                    cfg = ((0, l1), (x2, l2))
                    if self.ok(cfg, L) and not (wall is not None and wall <= x2 < wall + m):
                        states.add(self.canon(cfg, L, identical))
        states = sorted(states)
        idx = {s: i for i, s in enumerate(states)}
        M = L // m
        def period(c):
            for kk in range(1, M + 1):
                c2 = tuple(((x + kk * m) % L, l) for x, l in c)
                if self.canon(c2, L, identical) == c and (identical and sorted(c2) == sorted(c) or c2 == c):
                    return kk
            return M
        per = np.array([period(s) for s in states], float)
        R, Cc, V = [], [], []
        for ci, s in enumerate(states):
            R.append(ci); Cc.append(ci); V.append(self.diag(s, L))
            for i in range(2):
                for sgn in (1, -1):
                    c2 = self.move(s, i, sgn * m, L)
                    if self.ok(c2, L) and self.canon(c2, L, identical) in idx:
                        r = idx[self.canon(c2, L, identical)]
                        R.append(r); Cc.append(ci); V.append(-self.t * np.sqrt(per[ci] / per[r]))
                if self.tau:
                    c2 = self.move(s, i, 0, L, dl=1)
                    if self.ok(c2, L) and self.canon(c2, L, identical) in idx:
                        r = idx[self.canon(c2, L, identical)]
                        R.append(r); Cc.append(ci); V.append(self.tau * np.sqrt(per[ci] / per[r]))
            if self.X:
                (x1, l1), (x2, l2) = s
                if l1 != l2:
                    xa, xb = (x1, x2) if l1 == 0 else (x2, x1)
                    if (xb - xa) % L in (1, L - 1):
                        # (A_x,B_x+1) <-> (B_x,A_x+1): both particles switch legs in place
                        c2 = ((x1, 1 - l1), (x2, 1 - l2))
                        if self.ok(c2, L) and self.canon(c2, L, identical) in idx:
                            r = idx[self.canon(c2, L, identical)]
                            R.append(r); Cc.append(ci); V.append(self.X * np.sqrt(per[ci] / per[r]))
        n = len(states)
        H = sparse.coo_matrix((V, (R, Cc)), shape=(n, n)).tocsr()
        if n < 2000:
            w = np.linalg.eigvalsh(H.toarray())[:k]
        else:
            w = np.sort(eigsh(H, k=k, which='SA', tol=1e-12, ncv=40)[0])
        return w

    def eps_min(self):
        return -abs(self.tau)

    def p_of(self, dE):
        """momentum of each particle (Q=0) from the pair excess energy dE = 2(eps(p) - eps_min)."""
        x = 1 - dE / (4 * self.t)
        if x < -1:
            return np.nan
        return np.arccos(min(1.0, x)) / self.m

    def lengths(self, L, delta):
        w = self.spectrum(L, delta, k=3)
        dE = w - 2 * self.eps_min()
        p0, p1 = self.p_of(dE[0]), self.p_of(dE[1])
        a_e = (L - np.pi / p0) / 2 if p0 > 1e-12 else -np.inf
        a_o = (L - 2 * np.pi / p1) / 2 if p1 > 1e-12 else -np.inf
        return a_e, a_o, w


if __name__ == '__main__':
    import sys
    m = int(sys.argv[1]); tau = float(sys.argv[2])
    tb = TwoBody(m, tau=tau, kappa=1.0)
    for L in (m * 50, m * 100, m * 200):
        for d in range(0, m // 2 + 1):
            a_e, a_o, w = tb.lengths(L, d)
            print(L, 'delta', d, 'a_e %.4f a_o %.4f' % (a_e, a_o), 'E', np.round(w, 7))
