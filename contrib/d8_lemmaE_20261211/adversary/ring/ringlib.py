"""Generic ring of hard-core 'letters' (all operators commute between sites) and fermionic
local-rule candidates.  Adversary, Lemma E team, December 11 2026 (Claude Opus 5.5).

A model is: L sites, letters 0..d-1, list of on-site transitions (a -> b, amp) and bond
transitions ((a,b) -> (c,d), amp) applied on every bond (i, i+1 mod L), the closing bond
(L-1, 0) included.  Hermiticity is the caller's job (pass both directions).

A grading p: letter -> {0,1}.  For a spin operator element c -> c' let K = sites whose
p-value changes parity (p(c_k) != p(c'_k)).  The fixed-twist LOCAL RULE in sector sigma:
  |K| = 0                       : factor 1
  |K| = 2, bond not the cut     : factor 1               (JW of an even local op is itself)
  |K| = 2, the closing bond     : factor sigma * P_p(c)  (P_p = (-1)^{sum p}; fixed twist)
  |K| = 1 at site k             : factor s^p_{<k}(c)     (string-dropped local fermion op);
                                   for k = L-1 on the cut bond, P_p inside the string -> sigma
                                   if drop_global else kept.
Candidate partition function: Z_rule = sum_sigma Tr[ (1 + sigma P_proj)/2  e^{-beta H_rule^sigma} ].
If every term is p-even, Z_rule = Tr e^{-beta H} exactly (standard ring JW), with P_proj = P_p.
"""
import itertools
import numpy as np
from scipy.linalg import eigh


class Ring:
    def __init__(self, L, d, onsite, bondtr):
        self.L, self.d = L, d
        self.states = np.array(list(itertools.product(range(d), repeat=L)), dtype=np.int64)
        self.N = len(self.states)
        pw = d ** np.arange(L - 1, -1, -1)
        self.pw = pw
        self.elems = []  # (row, col, amp, sites tuple, is_cut)
        S = self.states
        for x in range(L):
            for (a, b, amp) in onsite:
                cols = np.nonzero(S[:, x] == a)[0]
                rows = cols + (b - a) * pw[x]
                for r, c in zip(rows, cols):
                    self.elems.append((r, c, amp, (x,), False))
        for i in range(L):
            j = (i + 1) % L
            for ((a, b), (c_, d_), amp) in bondtr:
                cols = np.nonzero((S[:, i] == a) & (S[:, j] == b))[0]
                rows = cols + (c_ - a) * pw[i] + (d_ - b) * pw[j]
                for r, c in zip(rows, cols):
                    self.elems.append((r, c, amp, (i, j), j == 0))

    def H_spin(self):
        H = np.zeros((self.N, self.N))
        for r, c, amp, _, _ in self.elems:
            H[r, c] += amp
        return H

    def parity(self, p):
        pv = np.array(p)[self.states]
        return pv, (-1.0) ** pv.sum(1)

    def H_rule(self, p, sigma, drop_global=True):
        pv, P = self.parity(p)
        H = np.zeros((self.N, self.N))
        L = self.L
        for r, c, amp, sites, cut in self.elems:
            K = [k for k in sites if pv[r, k] != pv[c, k]]
            if len(K) == 0:
                f = 1.0
            elif len(K) == 2:
                f = sigma * P[c] if cut else 1.0
            else:
                k = K[0]
                if cut and k == L - 1 and drop_global:
                    # s_{<L-1} = P * (-1)^{p_{L-1}}, P -> sigma
                    f = sigma * (-1.0) ** pv[c, L - 1]
                else:
                    f = (-1.0) ** pv[c, :k].sum()
            H[r, c] += amp * f
        return H

    def Z_rule(self, p, beta, proj_p=None, drop_global=True):
        _, Pproj = self.parity(proj_p if proj_p is not None else p)
        Z = 0.0
        for s in (1, -1):
            w, U = eigh(self.H_rule(p, s, drop_global))
            proj = 0.5 * (1 + s * Pproj)
            Z += float(np.sum(np.exp(-beta * w) * np.einsum('ik,i,ik->k', U, proj, U)))
        return Z

    def is_even(self, p):
        pv, _ = self.parity(p)
        bad = 0
        for r, c, amp, sites, cut in self.elems:
            if amp != 0 and (pv[r].sum() - pv[c].sum()) % 2:
                bad += 1
        return bad == 0


def Z_exact(H, beta):
    w = np.linalg.eigvalsh(H)
    return float(np.exp(-beta * w).sum())


def herm(pairs):
    out = []
    for (x, y, amp) in pairs:
        out.append((x, y, amp))
        if x != y:
            out.append((y, x, amp))
    return out
