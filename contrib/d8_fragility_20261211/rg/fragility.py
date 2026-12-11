"""General weak-coupling fragility tool for multi-point 1D spinless Fermi systems.

Input  : Fermi points a = 0..P-1 with momentum k_a (rad/cell), velocity v_a (signed, cell units),
         Bloch amplitudes u_a[orb] at the Fermi point, and a lattice interaction given as monomials
         W * c^dag_p c^dag_q c_r c_s  (p,q,r,s = (cell offset, orbital)), possibly 3-body.
Conventions: c_{x,i} = sum_a e^{i k_a x} u_a[i] psi_a(x);  H_int = (1/4) sum Gam[a,b,c,d] psi^dag_a psi^dag_b psi_d psi_c
         (Gam antisymmetric in (a,b) and (c,d); "c -> a, d -> b"). Forward densities: H contains
         sum_{a<b} g_ab rho_a rho_b with g_ab = Gam[a,b,a,b].
Outputs: (a) resonant quartic/sextic processes with mismatch, (b) projected vertices, (c) Luttinger
         matrix, positivity and Gaussian scaling dimensions of every resonant cosine (unequal velocities,
         exact symplectic diagonalisation), (d) one-loop patch RG (pp + ph, unequal velocities, near-resonant
         vertices switched off at l_q = ln(Lambda/q)), (e) survival thresholds.
Tags: (a),(b),(c) [exact given inputs]; (d),(e) [heuristic RG].
"""
import itertools
import numpy as np

TWOPI = 2 * np.pi


def wrap(x):
    return (np.asarray(x) + np.pi) % TWOPI - np.pi


class FermiSet:
    def __init__(self, k, v, u=None, Lambda=None, snap=1e-10, k_str=None):
        self.k = np.asarray(k, float)
        self.v = np.asarray(v, float)
        self.P = len(self.k)
        self.s = np.sign(self.v)
        self.av = np.abs(self.v)
        self.u = np.ones((self.P, 1), complex) if u is None else np.asarray(u, complex)
        # linearisation cutoff (momentum): half the smallest Fermi-point separation unless given
        sep = min(abs(wrap(self.k[i] - self.k[j])) for i in range(self.P) for j in range(i + 1, self.P))
        self.min_sep = sep
        self.Lambda = sep / 2 if Lambda is None else Lambda
        k = self.k
        # mismatch tensor for psi^dag_a psi^dag_b psi_d psi_c : q = k_a + k_b - k_c - k_d (mod 2pi)
        self.mis = np.abs(wrap(k[:, None, None, None] + k[None, :, None, None]
                               - k[None, None, :, None] - k[None, None, None, :]))
        if k_str is not None:  # recompute mismatches at high precision
            import mpmath as mp
            mp.mp.dps = 60
            K = [mp.mpf(x) for x in k_str]
            P = self.P
            S = [[K[a] + K[b] for b in range(P)] for a in range(P)]
            for a in range(P):
                for b in range(P):
                    for c in range(P):
                        for d in range(P):
                            x = S[a][b] - S[c][d]
                            self.mis[a, b, c, d] = float(abs(2 * mp.asin(mp.sin(x / 2))))
        self.mis[self.mis < snap] = 0.0  # 'exact within input precision'
        S = self.s
        opp = (S[:, None] != S[None, :])
        B = 1.0 / (np.pi * (self.av[:, None] + self.av[None, :]))
        self.Lpp = np.where(opp, B, 0.0)
        qs = np.unique(self.mis[(self.mis > 0) & (self.mis < self.Lambda)])
        # switch-off scales l_q = ln(Lambda/q), rounded up to a 0.05 grid (keeps the number of RK segments small)
        self.switch = np.unique(np.ceil(np.log(self.Lambda / qs) * 20) / 20) if len(qs) else np.array([])
        self.Lph = np.where(opp, -B, 0.0)

    # ---------------------------------------------------------------- (b) vertices
    def phi(self, a, mode):
        d, i = mode
        return np.exp(1j * self.k[a] * d) * self.u[a][i]

    def gamma_from_twobody(self, terms):
        """terms: list of (W, p, q, r, s) meaning W c^dag_p c^dag_q c_r c_s, modes (cell, orb).
        Returns antisymmetrised Gam (P,P,P,P)."""
        P = self.P
        # amplitude tables
        modes = sorted({m for t in terms for m in t[1:]})
        idx = {m: n for n, m in enumerate(modes)}
        A = np.array([[self.phi(a, m) for m in modes] for a in range(P)])  # (P, M)
        X = np.zeros((P, P, P, P), complex)  # coefficient of psi^dag_a psi^dag_b psi_d psi_c
        for W, p, q, r, s in terms:
            # W c^dag_p c^dag_q c_r c_s -> W conj(phi_a(p)) conj(phi_b(q)) phi_d(r) phi_c(s)  [a b ; c d] with d<-r, c<-s
            X += W * np.einsum('a,b,c,d->abcd', A[:, idx[p]].conj(), A[:, idx[q]].conj(), A[:, idx[s]], A[:, idx[r]])
        G = X - X.transpose(1, 0, 2, 3) - X.transpose(0, 1, 3, 2) + X.transpose(1, 0, 3, 2)
        return G

    def sextic_from_threebody(self, terms):
        """terms: (W, p1,p2,p3, r1,r2,r3) meaning W c^dag c^dag c^dag c c c. Returns raw (unsymmetrised)
        coefficient of psi^dag_a psi^dag_b psi^dag_c psi_f psi_e psi_d for listed resonant sextets only."""
        raise NotImplementedError

    # ---------------------------------------------------------------- (a) processes
    def quartic_processes(self, G=None, tol=1e-3):
        """Distinct non-forward quartics {a<b} <- {c<d} with mismatch < tol, sorted by mismatch."""
        out = []
        P = self.P
        for a, b in itertools.combinations(range(P), 2):
            for c, d in itertools.combinations(range(P), 2):
                if (a, b) >= (c, d):
                    continue
                q = self.mis[a, b, c, d]
                if q < tol:
                    amp = None if G is None else abs(G[a, b, c, d])
                    out.append(dict(out=(a, b), inn=(c, d), mismatch=float(q), amp=amp,
                                    chiral=self.label(a) + self.label(b) + "<-" + self.label(c) + self.label(d)))
        out.sort(key=lambda r: r['mismatch'])
        return out

    def sextic_processes(self, tol=1e-3, max_out=200):
        P = self.P
        trip = list(itertools.combinations(range(P), 3))
        sums = np.array([self.k[list(t)].sum() for t in trip])
        out = []
        for i in range(len(trip)):
            d = np.abs(wrap(sums[i] - sums[i + 1:]))
            for j in np.where(d < tol)[0]:
                t1, t2 = trip[i], trip[i + 1 + j]
                if set(t1) & set(t2):
                    continue  # reducible to a quartic times a density
                out.append(dict(out=t1, inn=t2, mismatch=float(d[j])))
        out.sort(key=lambda r: r['mismatch'])
        return out[:max_out]

    def label(self, a):
        return ("R" if self.s[a] > 0 else "L") + str(a)

    # ---------------------------------------------------------------- (c) Luttinger matrix
    def luttinger(self, G):
        """V_ab = |v_a| delta_ab + s_a s_b g_ab/(2 pi) (a != b), g_ab = Re Gam[a,b,a,b].
        Returns V, min eigenvalue, Gram matrix Gm (Delta(l) = l.Gm.l/2) and normal-mode speeds."""
        P = self.P
        g = np.real(np.einsum('abab->ab', G))
        np.fill_diagonal(g, 0.0)
        V = np.diag(self.av) + np.outer(self.s, self.s) * g / (2 * np.pi)
        ev = np.linalg.eigvalsh(V)
        if ev.min() <= 0:
            return dict(V=V, positive=False, min_eig=float(ev.min()), Gm=None, speeds=None)
        w, O = np.linalg.eigh(V)
        Vmh = O @ np.diag(w ** -0.5) @ O.T
        S = Vmh @ np.diag(self.s) @ Vmh
        lam, Q = np.linalg.eigh(S)
        Gm = Vmh @ Q @ np.diag(1 / np.abs(lam)) @ Q.T @ Vmh
        return dict(V=V, positive=True, min_eig=float(ev.min()), Gm=Gm, speeds=np.sort(1 / np.abs(lam)))

    def cosine_dims(self, G, procs):
        L = self.luttinger(G)
        res = []
        for p in procs:
            l = np.zeros(self.P)
            for a in p['out']:
                l[a] -= 1
            for c in p['inn']:
                l[c] += 1
            free = 0.5 * l @ l
            dim = 0.5 * l @ L['Gm'] @ l if L['positive'] else None
            res.append(dict(p, l=l.tolist(), dim_free=free, dim=dim))
        return L, res

    # ---------------------------------------------------------------- (d) one-loop patch RG
    def beta(self, G, mask):
        Gm = G * mask
        pp = -0.5 * np.einsum('abef,ef,efcd->abcd', Gm, self.Lpp, Gm, optimize=True)
        # ph: Gam[1,5,3,6] Gam[6,2,5,4] Lph[5,6] - (3<->4)
        A = np.einsum('aecf,fbed,ef->abcd', Gm, Gm, self.Lph, optimize=True)
        ph = A - A.transpose(0, 1, 3, 2)
        return (pp + ph) * mask

    def mask_at(self, l):
        lq = np.where(self.mis > 0, np.ceil(np.log(self.Lambda / np.where(self.mis > 0, self.mis, 1.0)) * 20) / 20, np.inf)
        return (lq > l + 1e-9).astype(float)

    def dimless(self, G):
        w = self.av ** 0.25
        den = 2 * np.pi * np.einsum('a,b,c,d->abcd', w, w, w, w)
        return G / den

    def flow(self, G0, lmax, threshold=1.0, dl=None, record=None):
        """RK4 in l with adaptive step; stops when max |dimensionless Gam| over currently resonant entries
        exceeds threshold or l reaches lmax. Returns dict(l_end, reason, G, history)."""
        G = G0.astype(complex).copy()
        l = 0.0
        hist = []
        while l < lmax:
            m = self.mask_at(l)
            gmax = np.abs(self.dimless(G) * m).max()
            if record is not None and (not hist or l - hist[-1][0] >= record):
                hist.append((l, gmax))
            if gmax > threshold:
                return dict(l_end=l, reason="strong", G=G, history=hist, gmax=gmax)
            h = min(0.02 / max(gmax, 1e-12), lmax - l) if dl is None else min(dl, lmax - l)
            # do not step across a mask change
            j = np.searchsorted(self.switch, l + 1e-12, side='right')
            if j < len(self.switch):
                h = min(h, self.switch[j] - l + 1e-12)
            k1 = self.beta(G, m)
            k2 = self.beta(G + h / 2 * k1, m)
            k3 = self.beta(G + h / 2 * k2, m)
            k4 = self.beta(G + h * k3, m)
            G = G + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            l += h
        m = self.mask_at(l)
        return dict(l_end=l, reason="lmax", G=G, history=hist, gmax=np.abs(self.dimless(G) * m).max())

    def critical_scale(self, G0, lmax, threshold=1.0, lo=1e-8, hi=1e3, iters=40):
        """Largest overall factor lam such that lam*G0 stays below threshold up to lmax (bisection, log scale)."""
        def ok(lam):
            return self.flow(lam * G0, lmax, threshold)["reason"] == "lmax"
        if not ok(lo):
            return lo
        if ok(hi):
            return hi
        for _ in range(iters):
            mid = np.sqrt(lo * hi)
            if ok(mid):
                lo = mid
            else:
                hi = mid
        return np.sqrt(lo * hi)


def resonant_part(fs, G, tol):
    """Zero all vertex entries with mismatch >= tol (keeps exactly/near resonant ones)."""
    return np.where(fs.mis < tol, G, 0.0)
