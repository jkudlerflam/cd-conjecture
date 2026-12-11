"""Leading constrained model K_m (resonant_liquids DERIVATION.md sec. 1) plus the DERIVED-type
label exchange (qubit_mobile_labels exchange_order/EXCHANGE.md), in residue-composition x
T^m-momentum sectors.

States: N hard-core particles on a ring of L = mM sites, consecutive cyclic gaps g obey
  q=1 (m=4): g >= 4 ;  q=3 (m=3): g >= 3, g != 4.
H = -t sum_j (b+_{j+m} b_j + h.c.) + sum_gaps V(g) + 2tN            (= H_m, threshold mu6=-2t)
    - J  X_long  - Js X_short
  V default: q=1: V(4)=-2, V(5)=10/3, V(6)=14/3 (t=1);  q=3: V(3)=-2t, V(8)=8 (=G8), t=128/3.
  X_long (derived eps^8 process, amplitude -t <=> J=+t):
     q=1: {x,x+5} <-> {x+1,x+8} and <-> {x-3,x+4}
     q=3: {x,x+5} <-> {x+2,x+9} and <-> {x-4,x+3}
  X_short (q=3 only): {x,x+5} <-> {x-1,x+6}     (gap 5 <-> 7, centre of mass conserved)
  A move is applied to a consecutive pair and kept iff the final configuration is allowed.
All moves conserve every residue number N_a; hops by m and both X conserve T^m.
Extra knobs: dV = {gap: shift} added to V; D_m-type shift is dV[m] (alpha term |g|^2/t D_m).
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

def params(q):
    if q == 1:
        return dict(m=4, t=1.0, V={4: -2.0, 5: 10/3, 6: 14/3},
                    long=[(5, 1, 3), (5, -3, -1)], short=[])
    if q == 3:
        t = 128/3
        return dict(m=3, t=t, V={3: -2*t, 8: 8.0},
                    long=[(5, 2, 4), (5, -4, -2)], short=[(5, -1, 1)])
    raise ValueError(q)

def gap_ok(g, m):
    return g >= 4 if m == 4 else (g >= 3 and g != 4)

def moves_list(mv):
    """(gfrom, d1, d2, forward?) plus reverses (gfrom+d2-d1, -d1, -d2, False).
    Forward (gap 5 -> 7) carries amplitude -J, reverse -conj(J)."""
    out = []
    for g, d1, d2 in mv:
        out.append((g, d1, d2, True)); out.append((g + d2 - d1, -d1, -d2, False))
    return out

def gaps_of(xs, L):
    N = len(xs)
    return [(xs[(i+1) % N] - xs[i]) % L or L for i in range(N)]

def mask_of(xs):
    s = 0
    for x in xs: s |= 1 << x
    return s

def positions(s, L):
    return [j for j in range(L) if s >> j & 1]

def enum_reps(L, m, N, compo):
    """Orbit representatives (min bitmask under T^m) in composition sector `compo`."""
    target = list(compo); reps = {}
    P = L // m; full = (1 << L) - 1
    def rot(s, k):
        sh = (m * k) % L
        return ((s << sh) | (s >> (L - sh))) & full if sh else s
    cnt = [0] * m
    xs = []
    def grow():
        n = len(xs)
        if n == N:
            if N == 1 or gap_ok(L - xs[-1] + xs[0], m):
                s = mask_of(xs)
                r = min(rot(s, k) for k in range(P))
                if r not in reps:
                    per = next(k for k in range(1, P + 1) if rot(r, k) == r)
                    reps[r] = per
            return
        last = xs[-1]
        # remaining particles need room: each further gap >= minimal gap (3 or 4)
        for j in range(last + 3, L):
            if not gap_ok(j - last, m): continue
            if L - j + xs[0] < 3: break
            a = j % m
            if cnt[a] >= target[a]: continue
            if (N - n - 1) * 3 > L - j: break
            cnt[a] += 1; xs.append(j); grow(); xs.pop(); cnt[a] -= 1
    for x0 in range(m):
        a = x0 % m
        if target[a] == 0: continue
        cnt[a] += 1; xs.append(x0); grow(); xs.pop(); cnt[a] -= 1
    return reps

class Sector:
    def __init__(self, q, L, compo, kidx=0, J=0.0, Js=None, dV=None, reps=None):
        p = params(q); self.q = q; m = self.m = p['m']; t = p['t']
        self.L, self.compo, self.N = L, tuple(compo), sum(compo)
        self.P = L // m; self.kidx = kidx; self.K = 2*np.pi*kidx/self.P
        V = dict(p['V'])
        for g, v in (dV or {}).items(): V[g] = V.get(g, 0.0) + v
        self.V = V; self.t = t
        Js = J if Js is None else Js
        self.reps_all = reps if reps is not None else enum_reps(L, m, self.N, compo)
        # keep reps compatible with K: exp(-i K per)=1
        self.basis = [r for r, per in self.reps_all.items()
                      if (kidx * per) % self.P == 0]
        self.index = {r: i for i, r in enumerate(self.basis)}
        cj = lambda z, f: z if f else np.conj(z)
        self.terms = [((g, d1, d2), cj(J, f)) for (g, d1, d2, f) in moves_list(p['long'])] + \
                     [((g, d1, d2), cj(Js, f)) for (g, d1, d2, f) in moves_list(p['short'])]
        self.full = (1 << L) - 1

    def rep_of(self, s):
        L, m, P = self.L, self.m, self.P; best = None; bl = 0
        for k in range(P):
            sh = (m * k) % L
            r = ((s << sh) | (s >> (L - sh))) & self.full if sh else s
            if best is None or r < best: best, bl = r, k
        # T^{bl} s = best  -> s = T^{-bl} best, i.e. l = -bl
        return best, -bl

    def diag(self, xs):
        e = 2 * self.t * self.N
        if self.N >= 2:
            for g in gaps_of(xs, self.L): e += self.V.get(g, 0.0)
        return e

    def off(self, xs):
        """Yield (amplitude, new positions) for all off-diagonal moves."""
        L, m, N, t = self.L, self.m, self.N, self.t
        for i in range(N):
            for d in (m, -m):
                ys = list(xs); ys[i] = (ys[i] + d) % L
                if self.valid(ys): yield -t, ys
        if N < 2: return
        for i in range(N):
            x, y = xs[i], xs[(i+1) % N]; g = (y - x) % L
            for (g0, d1, d2), amp in self.terms:
                if g != g0 or amp == 0: continue
                ys = list(xs); ys[i] = (x + d1) % L; ys[(i+1) % N] = (y + d2) % L
                if self.valid(ys): yield -amp, ys

    def valid(self, ys):
        zs = sorted(ys)
        if len(set(zs)) != len(zs): return False
        if len(zs) == 1: return True
        # ordering must be preserved cyclically (no passing): check gaps sum to L
        gs = gaps_of(zs, self.L)
        return all(gap_ok(g, self.m) for g in gs)

    def matrix(self):
        n = len(self.basis); rows, cols, vals = [], [], []
        per = self.reps_all
        for a, r in enumerate(self.basis):
            xs = positions(r, self.L)
            rows.append(a); cols.append(a); vals.append(self.diag(xs))
            for amp, ys in self.off(xs):
                s = mask_of(ys); b_r, l = self.rep_of(s)
                b = self.index.get(b_r)
                if b is None: continue
                rows.append(b); cols.append(a)
                vals.append(amp * np.exp(1j*self.K*l) * np.sqrt(per[r] / per[b_r]))
        H = sparse.coo_matrix((vals, (rows, cols)), shape=(n, n), dtype=complex).tocsr()
        if n and np.abs(H.imag).max() < 1e-12: H = H.real.astype(float)
        return H

def parts(q, L, compo, kidx, ratio=None, dV=None, reps=None, phase=1.0):
    """H0 (J=0) and X with H = H0 + J*X  (Js = ratio*J; ratio None -> 1 for q=3)."""
    r = 1.0 if ratio is None else ratio
    S0 = Sector(q, L, compo, kidx, J=0.0, Js=0.0, dV=dV, reps=reps)
    S1 = Sector(q, L, compo, kidx, J=phase, Js=r*phase, dV=dV, reps=S0.reps_all)
    H0 = S0.matrix(); X = S1.matrix() - H0
    return H0, X

def lowest(H, k=4):
    n = H.shape[0]
    if n == 0: return np.array([])
    if n <= 2500:
        return np.linalg.eigvalsh(H.toarray())[:k]
    return np.sort(eigsh(H, k=min(k, n-2), which='SA', tol=1e-10)[0])

def compositions(N, m, canonical=True):
    """Compositions of N into m residues; canonical = one per orbit of cyclic shift+reflection."""
    out = []
    def rec(pre, left, slots):
        if slots == 1: out.append(tuple(pre + [left])); return
        for a in range(left + 1): rec(pre + [a], left - a, slots - 1)
    rec([], N, m)
    if not canonical: return out
    seen = set(); res = []
    for c in out:
        orb = set()
        for k in range(m):
            cc = c[k:] + c[:k]; orb.add(cc); orb.add(tuple(reversed(cc)))
        key = min(orb)
        if key not in seen: seen.add(key); res.append(key)
    return res
