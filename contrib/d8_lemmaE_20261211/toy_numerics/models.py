"""Toy models (code sector + gapped defects) and Schrieffer-Wolff effective
code Hamiltonians extracted from open clusters.

All models are written in spin (tensor-product) language; the code sector of
each is the Jordan-Wigner image of a local U(1) fermion chain (spin-periodic
ring = fermion twist (-1)^(N-1)).

Model M1 ("neutral defect"): cell states 0, 1 (code: empty / one fermion),
  D (defect, neutral).  charges (0,1,0).
  H = sum_i [ -tau (|10><01| + h.c.) + V n_i n_{i+1}       (code; only when
            both cells are code)
            + lam [D]_i                                    (defect cost, H_0)
            + eps (|DD><00| + h.c.)                        (O: pair source)
            + eps1 (|D><0|_i + h.c.)                       (O: single defect)
            - mu (|D0><0D| + h.c.) - mu1 (|D1><1D| + h.c.) (defect motion)]

Model M2 ("d=8 mimic", charged heads with grading mismatch): cell states
  0, 1, A, B with charges (0, 2, -1, +1) as the d=8 letters 0,1,A,B.
  O: 00 -> AB and 00 -> BA (amplitude eps), the analogue of the wall pair
  source; conversion A1 <-> B0 and 1A <-> 0B (gam), the analogue of the d=8
  conversion; defect hopping mu; payload crossing a defect 1X <-> X1 with
  amplitude -tau*sigma_X, sigma_A = -1 (A fermionic relative to payload),
  sigma_B = +1 (B bosonic).  The pair source creates one "fermionic" and one
  "bosonic" head: in a fermion language where the payload is fermionic, O is
  fermion-odd (Lemma C mimic); in the spin language used here everything is
  local and ED is exact.

Model M3 ("two channels", n = 2): cell states (n_a, n_b) in {00,10,01,11}
  (index n_a + 2 n_b) plus D.  Code = two-orbital spinless fermions with
  JW-correct signs, hoppings tau_a, tau_b, on-site U n_a n_b and inter-cell
  V (n_a+n_b)(n_a+n_b)'.  O: pair source eps (|DD><00,00| + h.c.) and
  eps1 (|D><00| + h.c.).  jw=False (default used in the runs): the two
  channels are mutually bosonic (spin ladder), so N_a and N_b each carry their
  own twist (-1)^(N_a-1) and closed shells exist at N_a = N_b = J/2 for every
  even J; the charge label is Q = N_a + 100 N_b (both conserved).  jw=True
  gives mutually fermionic channels (one common twist).

Provenance: toy_numerics workstream, Claude Opus 5.5 subagent, 2026-12-11.
"""
import numpy as np
from math import factorial
from fractions import Fraction


def _b2(d, a, b):
    return a + d * b


def model_M1(tau=1.0, V=0.0, lam=10.0, eps=0.5, eps1=0.0, mu=0.0, mu1=0.0):
    d = 3
    h = np.zeros((9, 9))
    I = lambda a, b: _b2(3, a, b)
    h[I(1, 0), I(0, 1)] += -tau
    h[I(0, 1), I(1, 0)] += -tau
    h[I(1, 1), I(1, 1)] += V
    h[I(2, 2), I(0, 0)] += eps
    h[I(0, 0), I(2, 2)] += eps
    for (x, y, amp) in [(0, 0, mu), (1, 1, mu1)]:
        h[I(2, x), I(x, 2)] += -amp
        h[I(x, 2), I(2, x)] += -amp
    h1 = np.zeros((3, 3))
    h1[2, 0] = h1[0, 2] = eps1
    edef = np.array([0.0, 0.0, lam])
    return dict(name='M1', d=d, q=[0, 1, 0], code=np.array([1, 1, 0], bool),
                terms=[(2, h), (1, h1)], edef=edef, unit_charge=1)


def model_M2(tau=1.0, V=0.0, lam=10.0, eps=0.5, gam=0.5, mu=0.0, sigA=-1.0, sigB=1.0, tau_x=None):
    d = 4
    tx = tau if tau_x is None else tau_x
    h = np.zeros((16, 16))
    I = lambda a, b: _b2(4, a, b)
    def pair(b, a, amp):
        h[b, a] += amp
        h[a, b] += np.conj(amp)
    pair(I(1, 0), I(0, 1), -tau)
    h[I(1, 1), I(1, 1)] += V
    pair(I(2, 3), I(0, 0), eps)   # 00 -> AB
    pair(I(3, 2), I(0, 0), eps)   # 00 -> BA
    pair(I(3, 0), I(2, 1), gam)   # A1 -> B0
    pair(I(0, 3), I(1, 2), gam)   # 1A -> 0B
    for X in (2, 3):
        pair(I(X, 0), I(0, X), -mu)
    pair(I(1, 2), I(2, 1), -tx * sigA)
    pair(I(1, 3), I(3, 1), -tx * sigB)
    edef = np.array([0.0, 0.0, lam, lam])
    return dict(name='M2', d=d, q=[0, 2, -1, 1], code=np.array([1, 1, 0, 0], bool),
                terms=[(2, h)], edef=edef, unit_charge=2)


def model_M3(taua=1.0, taub=1.0, U=0.0, V=0.0, lam=10.0, eps=0.5, eps1=0.0, mu=0.0, jw=False):
    d = 5
    h = np.zeros((25, 25))
    I = lambda a, b: _b2(5, a, b)
    na = lambda c: c & 1
    nb = lambda c: (c >> 1) & 1
    for c1 in range(4):
        for c2 in range(4):
            # a-hop from cell 1 to cell 2: c^dag_{a,2} c_{a,1}; passes b_1
            if na(c1) == 1 and na(c2) == 0:
                s = (-1) ** nb(c1) if jw else 1
                n1, n2 = c1 - 1, c2 + 1
                h[I(n1, n2), I(c1, c2)] += -taua * s
                h[I(c1, c2), I(n1, n2)] += -taua * s
            # b-hop from cell 1 to cell 2: passes a_2
            if nb(c1) == 1 and nb(c2) == 0:
                s = (-1) ** na(c2) if jw else 1
                n1, n2 = c1 - 2, c2 + 2
                h[I(n1, n2), I(c1, c2)] += -taub * s
                h[I(c1, c2), I(n1, n2)] += -taub * s
            h[I(c1, c2), I(c1, c2)] += V * (na(c1) + nb(c1)) * (na(c2) + nb(c2))
    h[I(4, 4), I(0, 0)] += eps
    h[I(0, 0), I(4, 4)] += eps
    h[I(4, 0), I(0, 4)] += -mu
    h[I(0, 4), I(4, 0)] += -mu
    h1 = np.zeros((5, 5))
    h1[3, 3] = U
    h1[4, 0] = h1[0, 4] = eps1
    edef = np.array([0, 0, 0, 0, lam], float)
    return dict(name='M3', d=d, q=[0, 1, 100, 101, 0], code=np.array([1, 1, 1, 1, 0], bool),
                terms=[(2, h), (1, h1)], edef=edef, unit_charge=1)


def full_terms(m):
    """Ring terms of the full model (H_0 = defect cost included on-site)."""
    return m['terms'] + [(1, np.diag(m['edef']))]


# ---------------------------------------------------------------- clusters
def cluster_H(m, r):
    """Dense open-chain Hamiltonian of r cells (V part only) and H_0 diag."""
    d = m['d']
    D = d ** r
    H = np.zeros((D, D))
    states = np.arange(D)
    digs = np.array([(states // d ** k) % d for k in range(r)])  # r x D
    for (rr, h) in m['terms']:
        for i in range(r - rr + 1):
            loc = sum(digs[i + k] * d ** k for k in range(rr))
            B, A = np.nonzero(np.abs(h) > 1e-15)
            for a, b in zip(A, B):
                src = np.nonzero(loc == a)[0]
                dst = src.copy()
                for k in range(rr):
                    dst += ((b // d ** k) % d - (a // d ** k) % d) * d ** (i + k)
                np.add.at(H, (dst, src), h[b, a])
    E0 = m['edef'][digs].sum(0)
    charge = np.asarray(m['q'])[digs].sum(0)
    Pm = m['code'][digs].all(0)
    return H, E0, charge, Pm, digs


def _bern(n):
    # Bernoulli numbers B_n (B_1 = -1/2 convention irrelevant: even only)
    B = [Fraction(0)] * (n + 1)
    B[0] = Fraction(1)
    for k in range(1, n + 1):
        B[k] = -sum(Fraction(factorial(k), factorial(j) * factorial(k + 1 - j)) * B[j] for j in range(k))
    return B


ASIGN = 1.0


def sw_effective(V, E, Pm, nmax):
    """Bravyi-DiVincenzo-Loss Schrieffer-Wolff series (Ann. Phys. 326, 2793).
    H = diag(E) + V; P = {E-level of Pm states}, all P states must have equal E
    (here 0).  Returns list [H_eff,1, ..., H_eff,nmax] restricted to P."""
    B = _bern(2 * nmax + 2)
    a = {m: float(2 ** m * B[m] / factorial(m)) for m in range(2, 2 * nmax + 2, 2)}
    b = {m: float(2 * (2 ** (m + 1) - 1) * B[m + 1] / factorial(m + 1)) for m in range(1, 2 * nmax + 2, 2)}
    P = Pm
    Q = ~Pm
    blk = np.outer(P, P) | np.outer(Q, Q)
    Vd = np.where(blk, V, 0.0)
    Vod = V - Vd
    EP, EQ = E[P], E[Q]
    den = EP[:, None] - EQ[None, :]

    def L(X):
        M = np.zeros_like(X)
        M[np.ix_(P, Q)] = X[np.ix_(P, Q)] / den
        return M - M.conj().T

    S = {}
    memo = {}

    def Shat(n, X):
        return S[n] @ X - X @ S[n]

    def Sk(k, mm, which):
        key = (k, mm, which)
        if key in memo:
            return memo[key]
        X0 = Vod if which == 'od' else Vd
        if k == 0:
            res = X0 if mm == 0 else np.zeros_like(X0)
        elif mm < k:
            res = np.zeros_like(X0)
        else:
            res = np.zeros_like(X0)
            for n1 in range(1, mm - (k - 1) + 1):
                res = res + Shat(n1, Sk(k - 1, mm - n1, which))
        memo[key] = res
        return res

    out = [Vd[np.ix_(P, P)].copy()]
    S[1] = L(Vod)
    for n in range(2, nmax + 1):
        Hn = np.zeros_like(V)
        for j in range(1, n):
            if 2 * j - 1 > n - 1:
                break
            Hn = Hn + b[2 * j - 1] * Sk(2 * j - 1, n - 1, 'od')
        out.append(Hn[np.ix_(P, P)])
        if n < nmax:
            # S_n = L(Shat_{n-1}(Vd)) + ASIGN sum_j a_{2j} L(Shat^{2j}_{n-1}(Vod))
            # (signs adapted to H' = e^S H e^-S with [H_0, L(X)] = X_od)
            Sn = L(Sk(1, n - 1, 'd'))
            for j in range(1, n):
                if 2 * j > n - 1:
                    break
                Sn = Sn + ASIGN * a[2 * j] * L(Sk(2 * j, n - 1, 'od'))
            S[n] = Sn
    return out


def cluster_eff(m, r, nmax):
    """Effective code Hamiltonians of an open r-cell cluster, orders 1..nmax,
    as dense matrices on the code space (dc^r, code index base dc)."""
    d = m['d']
    H, E0, charge, Pm, digs = cluster_H(m, r)
    code_states = np.nonzero(m['code'])[0]
    cmap = -np.ones(d, int)
    cmap[code_states] = np.arange(len(code_states))
    dc = len(code_states)
    Dc = dc ** r
    outs = [np.zeros((Dc, Dc)) for _ in range(nmax)]
    for c in np.unique(charge[Pm]):
        sel = charge == c
        idx = np.nonzero(sel)[0]
        Hs = H[np.ix_(idx, idx)]
        Ps = Pm[idx]
        res = sw_effective(Hs, E0[idx], Ps, nmax)
        pidx = idx[Ps]
        cidx = sum(cmap[digs[k][pidx]] * dc ** k for k in range(r))
        for n in range(nmax):
            outs[n][np.ix_(cidx, cidx)] += res[n]
    return outs, dc


def eff_ring_terms(m, nmax, r=None):
    """Local ring terms for H_eff up to order nmax: G_r = F(r) - F(r-1)(x)1,
    F = cumulative effective Hamiltonian of the open r-cluster.
    Returns (terms, dc, locality_residual) where the residual compares
    G_r with 1(x)G_{r-1} padded (zero iff all connected terms fit)."""
    if r is None:
        r = nmax + 1
    outs_r, dc = cluster_eff(m, r, nmax)
    outs_r1, _ = cluster_eff(m, r - 1, nmax)
    F_r = sum(outs_r)
    F_r1 = sum(outs_r1)
    G = F_r - np.kron(np.eye(dc), F_r1)  # kron(A,B): A acts on high index = last site
    return [(r, G)], dc, G
