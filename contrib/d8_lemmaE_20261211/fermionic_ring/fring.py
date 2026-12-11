"""Core library: spin ring code, JW fermions, compatible families of skeleton
components, the gauge (string-net) construction and the parity-sector fermionic
formula.  numpy/scipy only.  See README.md (fermionic_ring) for the statement.

Conventions
  site j <-> tensor factor j (site 0 leftmost); n = |1><1|, Z = 1-2n = (-1)^n.
  JW: c_j = (prod_{i<j} Z_i) sigma^-_j ; string s_{<x} = prod_{i<x} Z_i ; P = prod_i Z_i.
  Linear order 0..L-1, JW cut on the bond (L-1, 0).
"""
import numpy as np
from scipy.linalg import expm
from itertools import product

I2 = np.eye(2); N1 = np.diag([0., 1.]); ZZ = np.diag([1., -1.])
SP = np.array([[0., 0.], [1., 0.]])   # sigma^+ = |1><0|
SM = SP.T.copy()                       # sigma^- = |0><1|


class Ring:
    def __init__(self, L):
        self.L = L; self.D = 2 ** L
        self.Zs = [self.site(ZZ, j) for j in range(L)]
        self.P = np.diag(np.prod([np.diag(z) for z in self.Zs], axis=0))
        self.c = [self.string(j) @ self.site(SM, j) for j in range(L)]
        self.cd = [m.T.conj() for m in self.c]
        self.n = [self.site(N1, j) for j in range(L)]

    def site(self, o, j):
        out = np.eye(1)
        for i in range(self.L):
            out = np.kron(out, o if i == j else I2)
        return out

    def string(self, x):
        """s_{<x} = prod_{i<x} Z_i (diagonal)."""
        d = np.ones(self.D)
        for i in range(x):
            d = d * np.diag(self.Zs[i])
        return np.diag(d)

    def embed(self, M, X):
        """Embed a 2^{|X|} matrix acting on sites X (listed in increasing order) into the ring."""
        X = sorted(X); k = len(X); L = self.L
        out = np.zeros((self.D, self.D), dtype=complex)
        Mr = M.reshape([2] * (2 * k))
        for idx in product(range(2), repeat=2 * k):
            v = Mr[idx]
            if v == 0:
                continue
            op = np.eye(1)
            for i in range(L):
                if i in X:
                    a = X.index(i); E = np.zeros((2, 2)); E[idx[a], idx[k + a]] = 1.
                    op = np.kron(op, E)
                else:
                    op = np.kron(op, I2)
            out += v * op
        return out

    def proj(self, p):
        return (np.eye(self.D) + p * self.P) / 2.


# ---------------------------------------------------------------- Hamiltonians
def terms_spin(R, t=1.0, V=0.7, mu=0.3, t2=0.4):
    """Local terms (support, operator) of the spin (code) ring: XXZ + NNN hop (JW-even) + chem. pot."""
    L = R.L; T = []
    for i in range(L):
        j = (i + 1) % L
        h = -t * (R.site(SP, i) @ R.site(SM, j) + R.site(SP, j) @ R.site(SM, i)) + V * R.n[i] @ R.n[j]
        T.append(({i, j}, h))
        if t2 and L >= 4:
            k = (i + 2) % L
            # spin image of c_i^dag c_k + h.c. on an open chain: sigma^+_i Z_{i+1} sigma^-_k
            h2 = -t2 * (R.site(SP, i) @ R.Zs[j] @ R.site(SM, k) + R.site(SP, k) @ R.Zs[j] @ R.site(SM, i))
            T.append(({i, j, k}, h2))
        T.append(({i}, mu * R.n[i]))
    return T


def terms_fermion(R, s, t=1.0, V=0.7, mu=0.3, t2=0.4):
    """Same model written directly with JW fermions, twisted: every hop that crosses the cut gets -s.
    (s = +1: antiperiodic, s = -1: periodic.)"""
    L = R.L; T = []
    for i in range(L):
        j = (i + 1) % L
        tw = -s if j < i else 1.0
        h = -t * tw * (R.cd[i] @ R.c[j] + R.cd[j] @ R.c[i]) + V * R.n[i] @ R.n[j]
        T.append(({i, j}, h))
        if t2 and L >= 4:
            k = (i + 2) % L
            tw2 = -s if k < i else 1.0
            h2 = -t2 * tw2 * (R.cd[i] @ R.c[k] + R.cd[k] @ R.c[i])
            T.append(({i, j, k}, h2))
        T.append(({i}, mu * R.n[i]))
    return T


def Heff(terms, S):
    D = terms[0][1].shape[0]
    H = np.zeros((D, D), dtype=complex)
    for X, h in terms:
        if not (X & S):
            H = H + h
    return H


# ---------------------------------------------------------------- families
def alive(intervals, tau, beta):
    """intervals: list of (cell, ton, toff); ton=None => always. Returns multiset parity set."""
    out = set()
    for (x, a, b) in intervals:
        if a is None:
            on = True
        elif a < b:
            on = a < tau < b
        else:
            on = (tau > a) or (tau < b)
        if on:
            out ^= {x}
    return out


def alive_set(intervals, tau, beta):
    out = set()
    for (x, a, b) in intervals:
        if a is None or (a < b and a < tau < b) or (a > b and (tau > a or tau < b)):
            out.add(x)
    return out


class Family:
    """comps: list of dicts with keys defects, events [(time, X, parity, op)], strands."""

    def __init__(self, R, comps, beta):
        self.R = R; self.comps = comps; self.beta = beta
        ev = []
        for ci, c in enumerate(comps):
            for e in c['events']:
                ev.append((e[0], ci, e))
        ev.sort(key=lambda z: z[0])
        self.ev = ev
        self.times = [z[0] for z in ev]

    def mids(self):
        ts = [0.] + self.times + [self.beta]
        return [(ts[k] + ts[k + 1]) / 2 for k in range(len(ts) - 1)], ts

    def S(self, tau):
        out = set()
        for c in self.comps:
            out |= alive_set(c['defects'], tau, self.beta)
        return out

    def strands(self, ci, tau):
        return alive(self.comps[ci]['strands'], tau, self.beta)

    def validate(self):
        R = self.R; eps = 1e-9; msgs = []
        for ci, c in enumerate(self.comps):
            nodd = sum(e[2] for e in c['events'])
            if nodd % 2:
                msgs.append(f'comp {ci}: odd number of odd events')
            for (t, X, par, op, *_) in c["events"]:
                Sb = alive_set(c['defects'], t - eps, self.beta); Sa = alive_set(c['defects'], t + eps, self.beta)
                if not (Sb ^ Sa) <= set(X):
                    msgs.append(f'comp {ci} t={t}: defect change outside X')
                sb = self.strands(ci, t - eps); sa = self.strands(ci, t + eps)
                bd = sb ^ sa
                if par:
                    bd = bd ^ {min(X)}
                if not (bd <= set(X)) or len(bd) % 2:
                    msgs.append(f'comp {ci} t={t}: strand change {bd} not a horizontal chain in X={X}')
                for cj, d in enumerate(self.comps):
                    if cj != ci and (alive_set(d['defects'], t, self.beta) & set(X)):
                        msgs.append(f'comp {ci} t={t}: slice meets defects of comp {cj}')
            mids, _ = self.mids()
            for tau in mids:
                if not self.strands(ci, tau) <= alive_set(c['defects'], tau, self.beta):
                    msgs.append(f'comp {ci} tau={tau:.3f}: strand off own defects')
                for cj, d in enumerate(self.comps):
                    if cj > ci and (alive_set(c['defects'], tau, self.beta) & alive_set(d['defects'], tau, self.beta)):
                        msgs.append(f'comps {ci},{cj} share a defect at tau={tau:.3f}')
        return msgs

    # ------------------------------------------------ spin side (exact skeleton trace)
    def spin_trace(self, terms):
        mids, ts = self.mids()
        M = expm(-(ts[1] - ts[0]) * Heff(terms, self.S(mids[0])))
        for k, (t, ci, e) in enumerate(self.ev):
            A = self.R.embed(e[3], e[1])
            M = expm(-(ts[k + 2] - ts[k + 1]) * Heff(terms, self.S(mids[k + 1]))) @ A @ M
        return np.trace(M)

    # ------------------------------------------------ fermion side
    def G(self, ci, tau):
        out = np.eye(self.R.D)
        for x in self.strands(ci, tau):
            out = out @ self.R.string(x)
        return out

    def own_fermion_ops(self, s):
        """For every event: the local fermion operator f_e^{(s)} (fitted in the 'alone' world)."""
        R = self.R; eps = 1e-9; out = []; res = []
        for (t, ci, e) in self.ev:
            A = R.embed(e[3], e[1])
            O = self.G(ci, t + eps) @ A @ self.G(ci, t - eps)
            pa = s * (-1) ** len(self.strands(ci, t + eps)); pb = s * (-1) ** len(self.strands(ci, t - eps))
            X = e[4] if len(e) > 4 else e[1]          # optional wider fit support (negative controls)
            f, r = fit_local(R, O, X, e[2], R.proj(pa), R.proj(pb))
            out.append(f); res.append(r)
        return out, max(res) if res else 0.

    def koszul(self):
        lab = [ci for (t, ci, e) in self.ev if e[2] == 1]
        inv = sum(1 for i in range(len(lab)) for j in range(i + 1, len(lab)) if lab[i] > lab[j])
        return (-1) ** inv

    def fermion_formula(self, model):
        R = self.R; mids, ts = self.mids(); total = 0.; worst = 0.
        sgnK = self.koszul() if not getattr(self, 'drop_koszul', False) else 1
        n0 = sum(len(self.strands(ci, mids[0])) for ci in range(len(self.comps)))
        parts = {}
        for s in (+1, -1):
            terms = terms_fermion(R, s, **model)
            fs, r = self.own_fermion_ops(s); worst = max(worst, r)
            M = expm(-(ts[1] - ts[0]) * Heff(terms, self.S(mids[0])))
            for k, f in enumerate(fs):
                M = expm(-(ts[k + 2] - ts[k + 1]) * Heff(terms, self.S(mids[k + 1]))) @ f @ M
            ZA = sgnK * np.trace(M); ZP = sgnK * np.trace(R.P @ M)
            parts[s] = (ZA, ZP)
            total += 0.5 * (ZA + s * (-1) ** n0 * ZP)
        return total, worst, parts, sgnK, n0


def fermion_monomials(R, X, parity):
    X = sorted(X); mons = []
    for choice in product(range(4), repeat=len(X)):
        if sum(1 for c in choice if c in (1, 2)) % 2 != parity:
            continue
        m = np.eye(R.D, dtype=complex)
        for i, ch in zip(X, choice):
            m = m @ [np.eye(R.D), R.c[i], R.cd[i], R.n[i]][ch]
        mons.append(m)
    return mons


def fit_local(R, O, X, parity, Pa, Pb):
    """Find the local fermion operator f on X (given parity) with Pa f Pb = Pa O Pb. Returns (f, rel. residual)."""
    mons = fermion_monomials(R, X, parity)
    Amat = np.array([(Pa @ m @ Pb).ravel() for m in mons]).T
    b = (Pa @ O @ Pb).ravel()
    coef, *_ = np.linalg.lstsq(Amat, b, rcond=None)
    f = sum(cf * m for cf, m in zip(coef, mons))
    r = np.linalg.norm(Amat @ coef - b) / max(np.linalg.norm(b), 1e-300)
    return f, r


def rand_op(k, parity, rng):
    """Random 2^k x 2^k matrix with definite parity w.r.t. prod Z on its k sites."""
    M = rng.normal(size=(2 ** k, 2 ** k)) + 1j * rng.normal(size=(2 ** k, 2 ** k))
    z = np.array([1.])
    for _ in range(k):
        z = np.kron(z, [1., -1.])
    PX = np.diag(z)
    return (M + (-1) ** parity * PX @ M @ PX) / 2
