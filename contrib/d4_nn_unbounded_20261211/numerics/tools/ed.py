"""Momentum-resolved sparse ED for translation-invariant nearest-neighbour rings.

Generic local dimension d, a d^2 x d^2 bond h in the basis |a> (x) |b> (index a*d+b, site j then site j+1).
H = sum_{j=0}^{L-1} h_{j,j+1} on a periodic ring.  Matrix-free (numba) matvec in momentum sectors, optional
U(1) charge sector (local integer charges q[a]; the bond must conserve them).

Conventions.  A configuration s = sum_j s_j d^j.  T moves the content of site j to site j+1.  Momentum
states |r,k> = N^-1/2 sum_l e^{-ikl} T^l |r>, k = 2 pi n / L, so T|r,k> = e^{ik}|r,k>.
Reps are the minimum integer over the orbit.  Checked against full ED in tests.py.

Usage:
    sec = Sector(h, d, L, n, charges=None, Q=None)
    E = sec.lowest(nev)                # sorted eigenvalues
    E, V = sec.lowest(nev, vecs=True)
    psi = sec.to_full(V[:, 0])          # full d^L vector (for entanglement)
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '2')
import numpy as np
import numba as nb
import scipy.sparse.linalg as sla


@nb.njit(cache=True)
def _rot(s, L, d, dL1):
    # T: site j -> j+1, i.e. digit at L-1 wraps to 0
    top = s // dL1
    return (s - top * dL1) * d + top


@nb.njit(cache=True)
def _build_map(L, d, qloc, Q, useQ):
    N = d ** L
    dL1 = d ** (L - 1)
    repof = np.full(N, -1, np.int64)   # representative integer for each state (or -1 if filtered)
    shift = np.zeros(N, np.int8)      # s = T^shift rep
    period = np.zeros(N, np.int8)
    for s in range(N):
        if repof[s] != -1:
            continue
        if useQ:
            t = s; qq = 0
            for j in range(L):
                qq += qloc[t % d]; t //= d
            if qq != Q:
                continue
        # orbit
        r = s; t = s; P = L
        for l in range(1, L + 1):
            t = _rot(t, L, d, dL1)
            if t == s:
                P = l
                break
            if t < r:
                r = t
        # assign shifts: walk from r
        t = r
        for l in range(P):
            repof[t] = r
            shift[t] = l
            period[t] = P
            t = _rot(t, L, d, dL1)
    return repof, shift, period


@nb.njit(cache=True)
def _matvec(x, out, reps, rep_index, repof, shift, period, L, d, bin_, bout, bval, kphase, pw):
    nr = reps.shape[0]
    for i in range(nr):
        out[i] = 0.0
    for i in range(nr):
        r = reps[i]
        Pr = period[r]
        xi = x[i]
        if xi == 0:
            continue
        for j in range(L):
            j2 = j + 1
            if j2 == L:
                j2 = 0
            a = (r // pw[j]) % d
            b = (r // pw[j2]) % d
            ab = a * d + b
            base = r - a * pw[j] - b * pw[j2]
            for e in range(bin_.shape[0]):
                if bin_[e] != ab:
                    continue
                o = bout[e]
                a2 = o // d
                b2 = o - a2 * d
                s2 = base + a2 * pw[j] + b2 * pw[j2]
                r2 = repof[s2]
                if r2 < 0:
                    continue
                i2 = rep_index[r2]
                if i2 < 0:
                    continue
                m = shift[s2]
                P2 = period[s2]
                # H|r,k> = sum c e^{ikm} sqrt(P_r/P_r2) |r2,k>  (|r> = T^0 r);  out = <r2|H|r>x_r
                out[i2] += bval[e] * kphase[m] * np.sqrt(Pr / P2) * xi
    return out


class Sector:
    def __init__(self, h, d, L, n, charges=None, Q=None, cache=None):
        h = np.asarray(h, complex)
        assert h.shape == (d * d, d * d)
        assert np.allclose(h, h.conj().T, atol=1e-12), 'bond not Hermitian'
        self.d, self.L, self.n = d, L, n
        self.k = 2 * np.pi * n / L
        useQ = charges is not None
        qloc = np.asarray(charges if useQ else np.zeros(d), np.int64)
        if cache is not None and cache.get('key') == (d, L, tuple(qloc), Q):
            repof, shift, period = cache['map']
        else:
            repof, shift, period = _build_map(L, d, qloc, 0 if Q is None else Q, useQ)
            if cache is not None:
                cache['key'] = (d, L, tuple(qloc), Q); cache['map'] = (repof, shift, period)
        self.repof, self.shift, self.period = repof, shift, period
        allreps = np.nonzero((repof == np.arange(repof.size)))[0]
        P = period[allreps].astype(np.int64)
        ok = ((n * P) % L) == 0   # e^{ik P} = 1
        self.reps = allreps[ok]
        self.rep_index = np.full(repof.size, -1, np.int64)
        self.rep_index[self.reps] = np.arange(self.reps.size)
        nz = np.nonzero(np.abs(h) > 1e-14)
        self.bout = nz[0].astype(np.int64); self.bin = nz[1].astype(np.int64)
        self.bval = h[nz].astype(complex)
        self.kphase = np.exp(1j * self.k * np.arange(L + 1))
        self.pw = d ** np.arange(L, dtype=np.int64)
        self.dim = self.reps.size

    def matvec(self, x):
        x = np.ascontiguousarray(x, complex).ravel()
        out = np.empty(self.dim, complex)
        return _matvec(x, out, self.reps, self.rep_index, self.repof, self.shift, self.period, self.L, self.d,
                       self.bin, self.bout, self.bval, self.kphase, self.pw)

    def dense(self):
        M = np.zeros((self.dim, self.dim), complex)
        e = np.zeros(self.dim, complex)
        for i in range(self.dim):
            e[:] = 0; e[i] = 1
            M[:, i] = self.matvec(e)
        return M

    def lowest(self, nev=4, vecs=False, tol=1e-10, v0=None):
        if self.dim == 0:
            return (np.array([]), None) if vecs else np.array([])
        if self.dim <= 2500:
            M = self.dense()
            w, V = np.linalg.eigh(M)
            w, V = w[:nev], V[:, :nev]
        else:
            op = sla.LinearOperator((self.dim, self.dim), matvec=self.matvec, dtype=complex)
            nev2 = min(nev, self.dim - 2)
            w, V = sla.eigsh(op, k=nev2, which='SA', tol=tol, v0=v0, ncv=min(self.dim - 1, max(4 * nev2 + 20, 60)))
            o = np.argsort(w); w, V = w[o], V[:, o]
        return (w, V) if vecs else w

    def to_full(self, v):
        """Expand a momentum eigenvector to the full d^L basis."""
        N = self.d ** self.L
        psi = np.zeros(N, complex)
        s = np.arange(N)
        r = self.repof
        good = r >= 0
        idx = np.full(N, -1, np.int64)
        idx[good] = self.rep_index[r[good]]
        good &= idx >= 0
        P = self.period[s[good]].astype(float)
        m = self.shift[s[good]].astype(float)
        # |r,k> = N^-1/2 sum_l e^{-ikl} T^l r ; amplitude of T^m r is (L/P) e^{-ikm} / sqrt(L^2/P)
        amp = np.exp(-1j * self.k * m) / np.sqrt(P)
        psi[good] = v[idx[good]] * amp
        return psi


def entropies(psi, d, L, ells):
    """Von Neumann entropies of contiguous blocks [0, ell) of a full ring state (site 0 = least significant)."""
    out = []
    # site j digit has stride d^j; reshape with C order puts site L-1 first
    T = psi.reshape([d] * L)          # axes: site L-1, ..., site 0
    for ell in ells:
        M = T.reshape(d ** (L - ell), d ** ell)  # columns = sites 0..ell-1
        sv = np.linalg.svd(M, compute_uv=False)
        p = sv ** 2; p = p[p > 1e-16]
        out.append(float(-(p * np.log(p)).sum()))
    return np.array(out)


def spectrum(h, d, L, nev=6, momenta=None, charges=None, Q=None):
    """Lowest nev levels in each momentum sector n (k=2 pi n/L).  Returns dict n -> eigenvalues."""
    cache = {}
    res = {}
    for n in (range(L) if momenta is None else momenta):
        sec = Sector(h, d, L, n, charges, Q, cache=cache)
        res[n] = sec.lowest(nev)
    return res


# ---------------------------------------------------------------------------------------------------------------
# Charge-sector ED without a d^L map (for longer rings in dilute sectors).  Several U(1) charges allowed:
# qloc has shape (d, m); the sector is sum_j qloc[s_j] = Q (length m).  States are enumerated by DFS, only orbit
# representatives (minimal integer) are stored, lookups rotate to the representative and binary-search.

@nb.njit(cache=True)
def _rep_of(s, L, d, dL1):
    r = s; t = s; m = 0
    for l in range(1, L + 1):
        t = _rot(t, L, d, dL1)
        if t == s:
            break
        if t < r:
            r = t; m = l
    # s = T^? r : we found r = T^m s, so s = T^{-m} r = T^{P-m} r
    return r, m


@nb.njit(cache=True)
def _period(s, L, d, dL1):
    t = s
    for l in range(1, L + 1):
        t = _rot(t, L, d, dL1)
        if t == s:
            return l
    return L


@nb.njit(cache=True)
def _enum(L, d, qloc, Q, maxn):
    m = qloc.shape[1]
    out = np.empty(maxn, np.int64)
    cnt = 0
    dig = np.zeros(L, np.int64)
    rem = np.zeros((L + 1, m), np.int64)
    # min/max achievable per remaining sites for pruning
    qmin = np.zeros(m, np.int64); qmax = np.zeros(m, np.int64)
    for c in range(m):
        qmin[c] = qloc[:, c].min(); qmax[c] = qloc[:, c].max()
    for c in range(m):
        rem[0, c] = Q[c]
    pw = np.ones(L, np.int64)
    for j in range(1, L):
        pw[j] = pw[j - 1] * d
    dL1 = pw[L - 1]
    j = 0
    dig[0] = -1
    while j >= 0:
        dig[j] += 1
        if dig[j] >= d:
            j -= 1
            continue
        ok = True
        left = L - j - 1
        for c in range(m):
            r = rem[j, c] - qloc[dig[j], c]
            if r < qmin[c] * left or r > qmax[c] * left:
                ok = False
                break
            rem[j + 1, c] = r
        if not ok:
            continue
        if j == L - 1:
            s = 0
            for i in range(L):
                s += dig[i] * pw[i]
            r, sh = _rep_of(s, L, d, dL1)
            if r == s:
                if cnt < maxn:
                    out[cnt] = s
                cnt += 1
        else:
            j += 1
            dig[j] = -1
    return out[:min(cnt, maxn)], cnt


@nb.njit(cache=True)
def _matvecQ(x, out, reps, periods, L, d, bin_, bout, bval, kphase, pw):
    nr = reps.shape[0]
    dL1 = pw[L - 1]
    for i in range(nr):
        out[i] = 0.0
    for i in range(nr):
        r = reps[i]
        Pr = periods[i]
        xi = x[i]
        if xi == 0:
            continue
        for j in range(L):
            j2 = j + 1
            if j2 == L:
                j2 = 0
            a = (r // pw[j]) % d
            b = (r // pw[j2]) % d
            ab = a * d + b
            base = r - a * pw[j] - b * pw[j2]
            for e in range(bin_.shape[0]):
                if bin_[e] != ab:
                    continue
                o = bout[e]
                a2 = o // d
                b2 = o - a2 * d
                s2 = base + a2 * pw[j] + b2 * pw[j2]
                r2, mm = _rep_of(s2, L, d, dL1)
                i2 = np.searchsorted(reps, r2)
                if i2 >= nr or reps[i2] != r2:
                    continue
                P2 = periods[i2]
                m = (P2 - mm) % P2      # s2 = T^m r2
                out[i2] += bval[e] * kphase[m] * np.sqrt(Pr / P2) * xi
    return out


class SectorQ:
    """Momentum sector n of the charge sector sum_j qloc[s_j] = Q (qloc: d x m integer array, Q: length m)."""

    def __init__(self, h, d, L, n, qloc, Q, maxn=60_000_000, reps_cache=None):
        h = np.asarray(h, complex)
        assert np.allclose(h, h.conj().T, atol=1e-12)
        qloc = np.asarray(qloc, np.int64).reshape(d, -1)
        Q = np.asarray(Q, np.int64).reshape(-1)
        self.d, self.L, self.n, self.k = d, L, n, 2 * np.pi * n / L
        key = (d, L, qloc.tobytes(), Q.tobytes())
        if reps_cache is not None and reps_cache.get('key') == key:
            reps, periods = reps_cache['val']
        else:
            reps, cnt = _enum(L, d, qloc, Q, maxn)
            reps = np.sort(reps)
            assert cnt <= maxn, 'sector too large'
            pw = d ** np.arange(L, dtype=np.int64)
            periods = np.array([_period(s, L, d, pw[L - 1]) for s in reps], np.int64) if reps.size < 2000 else _periods(reps, L, d)
            if reps_cache is not None:
                reps_cache['key'] = key; reps_cache['val'] = (reps, periods)
        ok = (n * periods) % L == 0
        self.reps = np.ascontiguousarray(reps[ok]); self.periods = np.ascontiguousarray(periods[ok])
        self.dim = self.reps.size
        nz = np.nonzero(np.abs(h) > 1e-14)
        self.bout = nz[0].astype(np.int64); self.bin = nz[1].astype(np.int64); self.bval = h[nz].astype(complex)
        self.kphase = np.exp(1j * self.k * np.arange(L + 1))
        self.pw = d ** np.arange(L, dtype=np.int64)

    def matvec(self, x):
        x = np.ascontiguousarray(x, complex).ravel()
        out = np.empty(self.dim, complex)
        return _matvecQ(x, out, self.reps, self.periods, self.L, self.d, self.bin, self.bout, self.bval, self.kphase, self.pw)

    dense = Sector.dense
    lowest = Sector.lowest

    def to_full_states(self, v):
        """Return (states, amplitudes) of the full-basis expansion (sparse)."""
        L, d = self.L, self.d
        S = []; A = []
        for i, r in enumerate(self.reps):
            P = self.periods[i]
            t = int(r)
            for m in range(P):
                S.append(t); A.append(v[i] * np.exp(-1j * self.k * m) / np.sqrt(P))
                top = t // d ** (L - 1); t = (t - top * d ** (L - 1)) * d + top
        return np.array(S), np.array(A)


@nb.njit(cache=True)
def _periods(reps, L, d):
    dL1 = d ** (L - 1)
    out = np.empty(reps.size, np.int64)
    for i in range(reps.size):
        out[i] = _period(reps[i], L, d, dL1)
    return out
