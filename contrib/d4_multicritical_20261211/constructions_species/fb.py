"""Few-body exact diagonalisation for U(1) d=4 nearest-neighbour rings.

Local states |0>,|1>,|2>,|3> carry charge q = (0,1,2,3) (on-site occupation 0..3); every bond used here conserves
sum_j q(s_j) = N.  For N particles on a ring of L sites the basis is enumerated directly (multisets of positions),
reduced by translations, and H(K) is assembled as a sparse matrix (vectorised numpy).  Checked against brute-force
full-space ED in selftest().
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

d = 4


def I(a, b):
    return a * d + b


def bond(t=1.0, U2=0.0, U3=0.0, V=0.0, sqrtfac=True, hops=None, pair=0.0, pairhops=None, trip=0.0, Vab=None):
    """U(1) bond (q = occupation 0..3).  Single transfers |a,b> -> |a-1,b+1> (and h.c.) with amplitude -t*sqrt(a(b+1))
    (sqrtfac) or -t; `hops` {(a,b): amp} overrides individual transfers (amp multiplies -1).  Pair transfers
    |a,b> -> |a-2,b+2> amplitude -pair (or pairhops dict); triplon transfer |3,0> -> |0,3> amplitude -trip.
    Diagonal: on-site energies U2 (n=2), U3 (n=3) split half/half over the two bonds; V n_i n_j or a 4x4 Vab.
    Right transfers plus h.c. give all left transfers; reflection symmetry holds iff amp(a,b) = amp(b+1,a-1)
    (true for sqrt factors), resp. pair amp(a,b) = amp(b+2,a-2)."""
    h = np.zeros((16, 16))

    def add(out, inn, amp):
        h[out, inn] += amp
        h[inn, out] += amp

    for a in range(1, 4):
        for b in range(0, 3):
            amp = t * (np.sqrt(a * (b + 1)) if sqrtfac else 1.0)
            if hops is not None and (a, b) in hops:
                amp = hops[(a, b)]
            if amp:
                add(I(a - 1, b + 1), I(a, b), -amp)      # right transfer + h.c. (= all left transfers)
    for a in (2, 3):
        for b in (0, 1):
            amp = pair if pairhops is None else pairhops.get((a, b), 0.0)
            if amp:
                add(I(a - 2, b + 2), I(a, b), -amp)
    if trip:
        add(I(0, 3), I(3, 0), -trip)
    os_ = np.array([0, 0, U2, U3], float)
    for a in range(4):
        for b in range(4):
            vv = V * a * b if Vab is None else Vab[a][b]
            h[I(a, b), I(a, b)] += 0.5 * (os_[a] + os_[b]) + vv
    assert np.allclose(h, h.T)
    return h


class Basis:
    def __init__(self, L, N, maxocc=3):
        self.L, self.N = L, N
        pw = d ** np.arange(L, dtype=np.int64)
        codes = []
        for c in itertools.combinations_with_replacement(range(L), N):
            occ = np.bincount(c, minlength=L)
            if occ.max() > maxocc:
                continue
            codes.append(int(np.dot(occ, pw)))
        codes = np.array(sorted(codes), np.int64)
        # rotations: T moves site j -> j+1
        top = d ** (L - 1)
        rots = np.empty((L, codes.size), np.int64)
        r = codes.copy()
        for m in range(L):
            rots[m] = r
            hi = r // top
            r = (r - hi * top) * d + hi
        rep = rots.min(0)
        # s = T^m rep  <=>  rep = T^{-m} s ; find m with rots[m'] of rep ... compute shift: smallest m with T^m(rep)=s
        reps, inv = np.unique(rep, return_inverse=True)
        # period of each rep
        ridx = np.searchsorted(codes, reps)
        rr = rots[:, ridx]
        per = np.array([np.argmax(rr[1:, i] == reps[i]) + 1 if np.any(rr[1:, i] == reps[i]) else L for i in range(reps.size)])
        # shift: s = T^m rep ; rots[m][rep_index_in_codes] == s
        shift = np.empty(codes.size, np.int64)
        Trep = rots[:, ridx[inv]]            # T^m rep for each code
        shift = np.argmax(Trep == codes[None, :], axis=0)
        self.codes, self.inv, self.shift, self.reps, self.per, self.pw = codes, inv, shift, reps, per, pw
        self.ridx = ridx

    def H(self, h, n):
        """Sparse H in momentum sector K = 2 pi n / L (basis: reps with compatible period)."""
        L = self.L
        K = 2 * np.pi * n / L
        ok = (n * self.per) % L == 0
        newidx = -np.ones(self.reps.size, np.int64)
        newidx[ok] = np.arange(ok.sum())
        rc = self.codes[self.ridx[ok]]
        Pr = self.per[ok]
        rows, cols, vals = [], [], []
        hn = np.nonzero(np.abs(h) > 1e-14)
        for j in range(L):
            j2 = (j + 1) % L
            a = (rc // self.pw[j]) % d
            b = (rc // self.pw[j2]) % d
            ab = a * d + b
            base = rc - a * self.pw[j] - b * self.pw[j2]
            for out, inn in zip(*hn):
                sel = np.nonzero(ab == inn)[0]
                if sel.size == 0:
                    continue
                a2, b2 = divmod(out, d)
                s2 = base[sel] + a2 * self.pw[j] + b2 * self.pw[j2]
                pos = np.searchsorted(self.codes, s2)
                ri = self.inv[pos]
                tgt = newidx[ri]
                good = tgt >= 0
                m = self.shift[pos]
                amp = h[out, inn] * np.exp(1j * K * m) * np.sqrt(Pr[sel] / self.per[ri])
                rows.append(tgt[good]); cols.append(sel[good]); vals.append(amp[good])
        D = int(ok.sum())
        if D == 0:
            return sp.csr_matrix((0, 0))
        M = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))
        return M

    def levels(self, h, n, nev=3):
        M = self.H(h, n)
        D = M.shape[0]
        if D == 0:
            return np.array([np.inf])
        if D <= 300:
            return np.linalg.eigvalsh(M.toarray())[:nev]
        return np.sort(sla.eigsh(M, k=min(nev, D - 2), which='SA', tol=1e-10)[0])


_B = {}


def basis(L, N):
    if (L, N) not in _B:
        _B[(L, N)] = Basis(L, N)
    return _B[(L, N)]


def disp(h, L, N, nev=1, ns=None):
    """Lowest nev levels at each momentum n = 0..L-1 (array L x nev)."""
    B = basis(L, N)
    ns = range(L) if ns is None else ns
    out = np.full((len(ns), nev), np.inf)
    for i, n in enumerate(ns):
        e = B.levels(h, n, nev)
        out[i, :len(e)] = e[:nev]
    return out


def selftest():
    rng = np.random.default_rng(1)
    hp = {k: rng.normal() for k in [(a, b) for a in range(1, 4) for b in range(3)]}
    Vab = rng.normal(size=(4, 4)); Vab = Vab + Vab.T
    h = bond(hops=hp, U2=rng.normal(), U3=rng.normal(), pair=0.3, trip=0.2, Vab=Vab)
    L = 6
    # full ED
    H = np.zeros((d ** L, d ** L))
    hr = h.reshape(4, 4, 4, 4)
    import functools
    for j in range(L):
        j2 = (j + 1) % L
        # build by explicit loops (small)
        for s in range(d ** L):
            dig = [(s // d ** i) % d for i in range(L)]
            for a2 in range(4):
                for b2 in range(4):
                    v = h[I(a2, b2), I(dig[j], dig[j2])]
                    if v:
                        nd = list(dig); nd[j] = a2; nd[j2] = b2
                        H[sum(x * d ** i for i, x in enumerate(nd)), s] += v
    q = np.array([sum((s // d ** i) % d for i in range(L)) for s in range(d ** L)])
    for N in range(1, 5):
        sel = q == N
        ef = np.sort(np.linalg.eigvalsh(H[np.ix_(sel, sel)]))
        B = Basis(L, N)
        ek = np.sort(np.concatenate([np.linalg.eigvalsh(B.H(h, n).toarray()) for n in range(L)]))
        print(N, ef.size, ek.size, np.abs(ef - ek).max())


if __name__ == '__main__':
    selftest()
