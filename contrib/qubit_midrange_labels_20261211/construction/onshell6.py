"""Dilute two-particle analysis of an order-6 effective operator h6 (P4 matrix on a ring):
read t, connected potentials V(d), and exchange paths out of gap-d0 states; on-shell ratio
R = |s|/|phi_r - phi_-r| (P, k -> 0) and lowest energies / bound states per residue sector."""
import numpy as np
import scipy.linalg as sl


def read(words, h6, h6_default, L, q):
    m = 4 if q == 1 else 3
    ok = (lambda g: g >= 4) if q == 1 else (lambda g: g >= 3 and g != 4)
    pos = {int(s): i for i, s in enumerate(words)}
    st = lambda *xs: sum(1 << (x % L) for x in xs)
    t = -h6[pos[st(m)], pos[st(0)]].real
    e0 = h6[pos[0], pos[0]].real; e1 = h6[pos[st(0)], pos[st(0)]].real
    dmax = (L - 1) // 2
    V = {d: float((h6[pos[st(0, d)], pos[st(0, d)]] - 2 * e1 + e0).real) for d in range(1, dmax + 1) if ok(d)}
    for d in V:
        if d + m in V:
            assert abs(h6[pos[st(0, d + m)], pos[st(0, d)]] + t) < 1e-8, 'relative hop is not -t'
    D = h6 - h6_default
    paths = {}
    for r in range(1, m):
        d0 = min(d for d in V if d % m == r)
        for y, i in pos.items():
            if bin(y).count('1') != 2 or abs(D[i, pos[st(0, d0)]]) < 1e-9:
                continue
            xs = [j for j in range(L) if y >> j & 1]
            g = (xs[1] - xs[0]) % L
            if g % m == 0:
                continue
            for a_, b_ in ((xs[0], xs[1]), (xs[1], xs[0])):
                d1 = (a_ + L // 2) % L - L // 2; d2 = (b_ - d0 + L // 2) % L - L // 2
                gg = (b_ - a_) % L
                if abs(d1) <= 6 and abs(d2) <= 6 and gg <= dmax and gg % m == (-r) % m:
                    paths.setdefault(r, []).append((d1, d2, complex(D[i, pos[st(0, d0)]]), gg))
    return dict(m=m, t=float(t), V=V, paths=paths)


class TwoBody:
    def __init__(self, data):
        self.m, self.t, self.V, self.paths = data['m'], data['t'], data['V'], data['paths']

    def chain(self, r, nn):
        ds = [d for d in sorted(self.V) if d % self.m == r]
        ds += [ds[-1] + self.m * k for k in range(1, nn - len(ds) + 1)]
        return ds[:nn]

    def lam(self, rA, rB, P, scale=1.0):
        return scale * sum(a * np.exp(1j * P * (d1 + d2) / (2 * self.m)) for d1, d2, a, g in self.paths.get(rA, [])
                           if g % self.m == rB)

    def H_sector(self, rs, P, scale=1.0, nn=700):
        tau = 2 * self.t * np.cos(P / 2)
        N = nn * len(rs); H = np.zeros((N, N), complex)
        for b, r in enumerate(rs):
            for n, d in enumerate(self.chain(r, nn)):
                H[b * nn + n, b * nn + n] = self.V.get(d, 0.)
                if n + 1 < nn:
                    H[b * nn + n, b * nn + n + 1] = H[b * nn + n + 1, b * nn + n] = -tau
        if len(rs) == 2:
            lam = self.lam(rs[0], rs[1], P, scale)
            H[0, nn] += lam; H[nn, 0] += np.conj(lam)
        return H, tau

    def scatter(self, rA, rB, P, k, scale):
        tau = 2 * self.t * np.cos(P / 2); E = -2 * tau * np.cos(k)
        dA, dB = self.chain(rA, 80), self.chain(rB, 80)
        nv = max(len([d for d in self.V if d % self.m == rA]), len([d for d in self.V if d % self.m == rB])) + 2
        lam = self.lam(rA, rB, P, scale)
        N = nv; nunk = 2 * (N + 1) + 2
        M = np.zeros((nunk, nunk), complex); rhs = np.zeros(nunk, complex)
        iA = lambda n: n; iB = lambda n: N + 1 + n; ir = 2 * (N + 1); is_ = ir + 1
        row = 0
        for ch, idx, ds in (('A', iA, dA), ('B', iB, dB)):
            for n in range(N):
                M[row, idx(n)] += self.V.get(ds[n], 0.) - E
                if n > 0: M[row, idx(n - 1)] += -tau
                M[row, idx(n + 1)] += -tau
                if n == 0:
                    M[row, iB(0) if ch == 'A' else iA(0)] += lam if ch == 'A' else np.conj(lam)
                row += 1
        n = N
        M[row, iA(n)] = 1; M[row, ir] = -np.exp(1j * k * n); rhs[row] = np.exp(-1j * k * n); row += 1
        M[row, iB(n)] = 1; M[row, is_] = -np.exp(1j * k * n); row += 1
        for ch, idx in (('A', iA), ('B', iB)):
            M[row, idx(n)] += -E; M[row, idx(n - 1)] += -tau
            if ch == 'A':
                M[row, ir] += -tau * np.exp(1j * k * (n + 1)); rhs[row] += tau * np.exp(-1j * k * (n + 1))
            else:
                M[row, is_] += -tau * np.exp(1j * k * (n + 1))
            row += 1
        sol = np.linalg.lstsq(M[:row], rhs[:row], rcond=None)[0]
        return sol[ir], sol[is_]

    def ratio(self, P=0.0, k=0.005):
        """On-shell |s|/|dphi| at the actual exchange strength (scale 1) and per unit link (small)."""
        rA = 5 % self.m; rB = (-5) % self.m
        a0, _ = self.scatter(rA, rB, P, k, 0.0); b0, _ = self.scatter(rB, rA, P, k, 0.0)
        dphi = abs(np.angle(a0 / b0))
        _, s1 = self.scatter(rA, rB, P, k, 1.0)
        _, s_small = self.scatter(rA, rB, P, k, 1e-4)
        return dict(P=P, k=k, dphi=float(dphi), s=float(abs(s1)), R=float(abs(s1) / dphi),
                    R_linear=float(abs(s_small) / 1e-4 / dphi), T_exchange=float(abs(s1) ** 2))

    def lowest(self, scale=1.0, Ps=np.linspace(0, np.pi, 13)):
        """Lowest two-particle energy per sector (min over P) relative to the global threshold -4t."""
        m = self.m
        sectors = {'same(r=0)': [0]}
        for r in range(1, m):
            if r < (-r) % m:
                sectors[f'mixed(r={r},{(-r) % m})'] = [r, (-r) % m]
            elif r == (-r) % m:
                sectors[f'mixed(r={r})'] = [r]
        out = {}
        for name, rs in sectors.items():
            best = None
            for P in Ps:
                H, tau = self.H_sector(rs, P, scale)
                e = sl.eigvalsh(H, subset_by_index=[0, 0])[0]
                b = e + 2 * tau                      # binding relative to this P's threshold
                if best is None or e < best[0]:
                    best = (float(e), float(P), float(b))
            out[name] = dict(E_min=best[0], P=best[1], below_threshold_minus4t=best[0] + 4 * self.t)
        return out

    def Jc(self, P=0.0, hi=10.0):
        """smallest link scale at which the mixed sector binds at P (bisection on the scale factor)."""
        rs = [5 % self.m, (-5) % self.m]
        def bind(s):
            H, tau = self.H_sector(rs, P, s, nn=1500)
            return sl.eigvalsh(H, subset_by_index=[0, 0])[0] + 2 * tau
        if bind(hi) > -1e-7:
            return None
        lo = 0.0
        for _ in range(40):
            mid = (lo + hi) / 2
            if bind(mid) < -1e-7: hi = mid
            else: lo = mid
        return hi
