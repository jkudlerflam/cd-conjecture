"""Leading constrained effective model H_m (resonant_liquids DERIVATION.md sec. 1) plus
label-changing perturbations, in a translation-symmetric occupation basis.

States: bitmask over L sites, N hard-core particles with adjacent cyclic gaps g obeying
  m=4 (q=1): g>=4 ;  m=3 (q=3): g>=3 and g!=4.
(These are exactly the P3 / P_{not 1,2,4} constraints: all other pair distances are
automatically allowed.)

H_m = -t sum_j (b+_{j+m} b_j + h.c.) + sum_gaps V(g) + 2tN,
  m=4: t=1,     V(4)=-2*lam, V(5)=10/3, V(6)=14/3   (lam=1 is the literal model)
  m=3: t=128/3, V(3)=-2t*lam, V(8)=8 (G8)
Extra terms:
  -J X : label exchange.  For two cyclically adjacent particles at x, y=x+g with
         r=g mod m != 0 and g<=R, move (x,y)->(x+d, y-d) for d in {r, r-m}.
         Each particle takes the other's residue; every residue number N_a, the
         centre of mass and inversion are conserved; gap residue r -> -r.
  tau T1 : one-body nearest-neighbour hop tau b+_{j+1} b_j + h.c. (changes one residue).
Diagonal potentials depend only on gaps, which is checked against leading.py.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

PAR = {4: dict(t=1.0), 3: dict(t=128/3)}


def gap_ok(g, m):
    return g >= 4 if m == 4 else (g >= 3 and g != 4)


def positions(s, L):
    return [j for j in range(L) if s >> j & 1]


def all_states(L, m, N):
    out = []
    def grow(xs):
        if len(xs) == N:
            w = L - xs[-1] + xs[0]
            if N == 1 or gap_ok(w, m):
                out.append(sum(1 << j for j in xs))
            return
        for j in range(xs[-1] + 1, L):
            if gap_ok(j - xs[-1], m):
                grow(xs + [j])
    for x0 in range(L):
        grow([x0])
    return out


def rot(s, sh, L, mask):
    sh %= L
    return ((s << sh) | (s >> (L - sh))) & mask


def comp(s, L, m):
    c = [0] * m
    for j in positions(s, L):
        c[j % m] += 1
    return tuple(c)


class Sector:
    """Momentum sector under translation by `step` sites (step=m keeps residues)."""
    def __init__(self, L, m, N, step, kidx, compo=None, states=None):
        self.L, self.m, self.N, self.step, self.kidx = L, m, N, step, kidx
        self.P = L // step
        self.k = 2 * np.pi * kidx / self.P
        self.mask = (1 << L) - 1
        if isinstance(states, Table):
            pool = states.reps_by(compo)
        else:
            states = all_states(L, m, N) if states is None else states
            pool = []
            for s in states:
                if compo is not None and comp(s, L, m) != compo:
                    continue
                r, R = self.rep(s)
                if r == s:
                    pool.append((s, R))
        reps = {s: R for s, R in pool if (kidx * R) % self.P == 0}
        self.reps = sorted(reps)
        self.R = np.array([reps[s] for s in self.reps])
        self.index = {s: i for i, s in enumerate(self.reps)}
        self.allowed_periods = reps

    def rep(self, s):
        best, l, R = s, 0, self.P
        c = s
        for r in range(1, self.P + 1):
            c = rot(c, self.step, self.L, self.mask)
            if c == s:
                R = r
                break
            if c < best:
                best, l = c, r
        return best, R

    def rep_shift(self, s):
        """return (rep, l) with s = T^{-l}... we return l such that rot(s, l*step) == rep."""
        best, l = s, 0
        c = s
        for r in range(1, self.P):
            c = rot(c, self.step, self.L, self.mask)
            if c == s:
                break
            if c < best:
                best, l = c, r
        return best, l


def moves(s, L, m, J, tau, R):
    """Off-diagonal moves: list of (new_state, amplitude) for <new|H|s>."""
    t = PAR[m]['t']
    xs = positions(s, L)
    N = len(xs)
    out = []
    occ = set(xs)
    def ok(new):
        ys = sorted(new)
        if len(set(ys)) != N:
            return False
        for i in range(N):
            g = (ys[(i + 1) % N] - ys[i]) % L if N > 1 else L
            if N > 1 and not gap_ok(g, m):
                return False
        return True
    for i, x in enumerate(xs):
        for d, amp in ((m, -t), (-m, -t), (1, tau), (-1, np.conj(tau))):
            if amp == 0:
                continue
            y = (x + d) % L
            if y in occ:
                continue
            new = [z for z in xs if z != x] + [y]
            if ok(new):
                out.append((s ^ (1 << x) ^ (1 << y), amp))
    if J != 0 and N >= 2:
        for i in range(N):
            x, y = xs[i], xs[(i + 1) % N]
            g = (y - x) % L
            if N == 2 and i == 1 and False:
                pass
            r = g % m
            if r == 0 or g > R:
                continue
            for d in (r, r - m):
                nx, ny = (x + d) % L, (y - d) % L
                if g - 2 * d <= 0:
                    continue
                new = [z for k, z in enumerate(xs) if k != i and k != (i + 1) % N] + [nx, ny]
                if ok(new):
                    ns = 0
                    for z in new:
                        ns |= 1 << z
                    out.append((ns, -J))
    return out


def diag(s, L, m, lam, kap=1.0):
    t = PAR[m]['t']
    xs = positions(s, L)
    N = len(xs)
    e = 2 * t * N
    if N < 2:
        return e
    for i in range(N):
        g = (xs[(i + 1) % N] - xs[i]) % L
        if m == 4:
            e += {4: -2 * lam, 5: kap * 10 / 3, 6: kap * 14 / 3}.get(g, 0.0)
        else:
            e += {3: -2 * t * lam, 8: kap * 8.0}.get(g, 0.0)
    return e


def hamiltonian(sec, J=0.0, tau=0.0, lam=1.0, R=None, kap=1.0):
    L, m = sec.L, sec.m
    R = 3 * m if R is None else R
    rows, cols, vals = [], [], []
    for a, s in enumerate(sec.reps):
        rows.append(a); cols.append(a); vals.append(diag(s, L, m, lam, kap))
        for ns, amp in moves(s, L, m, J, tau, R):
            rb, l = sec.rep_shift(ns)
            b = sec.index.get(rb)
            if b is None:
                continue
            # rot(ns, l*step) = rb, i.e. ns = T^{-l} rb ; phase convention below is
            # validated against unsymmetrised ED in tests.py
            vals.append(amp * np.exp(1j * sec.k * l) * np.sqrt(sec.R[a] / sec.R[b]))
            rows.append(b); cols.append(a)
    n = len(sec.reps)
    return sparse.coo_matrix((vals, (rows, cols)), shape=(n, n), dtype=complex).tocsr()


def lowest(H, k=4):
    n = H.shape[0]
    if n == 0:
        return np.array([])
    if n <= 600:
        return np.linalg.eigvalsh(H.toarray())[:k]
    return np.sort(eigsh(H, k=min(k, n - 2), which='SA', tol=1e-10)[0])


class Table:
    """Cache of T^step representatives (with period and residue composition) for (L,m,N)."""
    def __init__(self, L, m, N, step):
        self.L, self.m, self.N, self.step = L, m, N, step
        tmp = Sector.__new__(Sector)
        tmp.L, tmp.step, tmp.P, tmp.mask = L, step, L // step, (1 << L) - 1
        self.data = {}
        for s in all_states(L, m, N):
            r, R = Sector.rep(tmp, s)
            if r == s:
                key = comp(s, L, m) if step % m == 0 else None
                self.data.setdefault(key, []).append((s, R))
    def reps_by(self, compo):
        if compo is None:
            return [x for v in self.data.values() for x in v]
        return self.data.get(compo, [])
