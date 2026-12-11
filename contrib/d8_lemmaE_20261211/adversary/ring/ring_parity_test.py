#!/usr/bin/env python3
"""Adversary test for a fermionic (parity-sector, twisted) form of Lemma E on the RING.

Physical model (hard-core bosons / qubits, all operators commute between sites):
  cell letters 0, 1 (code; n = 1 on letter 1), D (defect that has absorbed one code particle),
  E (charge-neutral defect).  Charge: Q(0)=0, Q(1)=Q(D)=1, Q(E)=0.  Every term conserves Q.
  H = sum_bonds [ -t (|01><10| + h.c.) + V n n ]  (code, all L bonds incl. the closing bond)
    + mu N_1 + Delta_D N_D + Delta_E N_E
    + g  sum_x (|D><1|_x + h.c.)            ODD code constituent (code parity flips)
    + g2 sum_bonds (|EE><00| + h.c.) + g3 sum_x (|E><0|_x + h.c.)   EVEN creation
    + hops  D0<->0D (h0), D1<->1D (h1), E0<->0E (e0), E1<->1E (e1) on all bonds incl. the cut.
  Defect cells carry a frozen code factor omega = |0> (as in construction/ section 2), so the code
  JW string s_{<x} = prod_{y<x} (-1)^{n_y} counts letter 1 only.

The claimed fermionic form (construction/ section 7, or the parity-sector repair) is
  Z = sum_sigma Tr[ P_sigma e^{-beta H_F^(sigma)} ]  (P_sigma = time-0 code parity projector),
where H_F^(sigma) is obtained by the LOCAL rule:
  * even terms not crossing the cut: unchanged (JW of a local even op is itself);
  * odd terms at x: the local fermion operator c_x (x) |D><vac| = s_{<x} T  (string dropped
    from the spin operator, i.e. string carried as part of the fermion);
  * even terms that move a code particle across the cut bond (L-1,0): fixed sign
    "sigma" in place of the code parity, i.e. matrix sigma * P_code * T.
Since H_F^(sigma) is a local fermion Hamiltonian with a fixed twist, its Dyson/cluster expansion
gives exactly sum_sigma Tr_F[P_sigma e^{-beta H_code^sigma} T exp(W_F)] with W_F built by the local
rule.  We compare with the exact Tr e^{-beta H}.  Variants of the rule are listed in RULES.
"""
import itertools, json, sys
import numpy as np
from scipy.linalg import eigh

LET = ['0', '1', 'D', 'E']


def build(L, p, letters=4):
    states = list(itertools.product(range(letters), repeat=L))
    idx = {s: k for k, s in enumerate(states)}
    N = len(states)
    occ = np.array([[1 if s[i] == 1 else 0 for i in range(L)] for s in states])
    Pc = (-1.0) ** occ.sum(1)

    def string_lt(x):
        return (-1.0) ** occ[:, :x].sum(1)

    terms = []  # (matrix, kind, info)

    def onsite(x, trans):
        M = np.zeros((N, N))
        for k, s in enumerate(states):
            for (a, b, amp) in trans:
                if s[x] == a:
                    s2 = list(s); s2[x] = b
                    M[idx[tuple(s2)], k] += amp
        return M

    def bond(i, j, trans):
        M = np.zeros((N, N))
        for k, s in enumerate(states):
            for ((a, b), (c, d), amp) in trans:
                if s[i] == a and s[j] == b:
                    s2 = list(s); s2[i] = c; s2[j] = d
                    M[idx[tuple(s2)], k] += amp
        return M

    def herm(tr2):
        out = []
        for (ab, cd, amp) in tr2:
            out.append((ab, cd, amp)); out.append((cd, ab, amp))
        return out

    D, E = 2, 3
    for i in range(L):
        j = (i + 1) % L
        cut = (j == 0)
        # code hop moves a code particle across bond (i,j): crossing type if cut
        terms.append((bond(i, j, herm([((1, 0), (0, 1), -p['t'])])), 'move', cut))
        terms.append((bond(i, j, [((1, 1), (1, 1), p['V'])]), 'diag', cut))
        if letters > 2:
            terms.append((bond(i, j, herm([((D, 0), (0, D), p['h0'])])), 'diag_like', cut))
            # D <-> 1 exchange moves a code particle across the bond (from j to i or i to j)
            terms.append((bond(i, j, herm([((D, 1), (1, D), p['h1'])])), 'move', cut))
        if letters > 3:
            terms.append((bond(i, j, herm([((E, 0), (0, E), p['e0'])])), 'diag_like', cut))
            terms.append((bond(i, j, herm([((E, 1), (1, E), p['e1'])])), 'move', cut))
            terms.append((bond(i, j, herm([((0, 0), (E, E), p['g2'])])), 'diag_like', cut))
    for x in range(L):
        terms.append((onsite(x, [(1, 1, p['mu'])]), 'diag', False))
        if letters > 2:
            terms.append((onsite(x, [(D, D, p['DD'])]), 'diag', False))
            terms.append((onsite(x, [(1, D, p['g']), (D, 1, p['g'])]), ('odd', x), False))
        if letters > 3:
            terms.append((onsite(x, [(E, E, p['DE'])]), 'diag', False))
            terms.append((onsite(x, [(0, E, p['g3']), (E, 0, p['g3'])]), 'diag_like', False))
    return dict(N=N, L=L, Pc=Pc, string_lt=string_lt, terms=terms, occ=occ)


def H_spin(B):
    return sum(T for T, _, _ in B['terms'])


def H_claim(B, sigma, rule):
    L = B['L']; Pc = B['Pc']
    H = np.zeros((B['N'], B['N']))
    for T, kind, cut in B['terms']:
        if isinstance(kind, tuple):  # odd at x
            x = kind[1]
            if rule['odd'] == 'left':
                S = B['string_lt'](x)
            elif rule['odd'] == 'right':  # s_{>x}
                S = B['string_lt'](L) * B['string_lt'](x + 1)
            elif rule['odd'] == 'none':
                S = np.ones(B['N'])
            H += S[:, None] * T  # S commutes with T (T acts at x only)
        elif kind == 'move' and cut:
            if rule['cut'] == 'sigma':
                H += sigma * (Pc[:, None] * T)
            elif rule['cut'] == 'spin':
                H += T
        else:
            H += T
    return H


def Z_of(H, beta):
    w = np.linalg.eigvalsh(H)
    return np.exp(-beta * w).sum()


def Z_sector(H, Pc, sigma, beta):
    w, U = eigh(H)
    proj = 0.5 * (1 + sigma * Pc)
    # Tr[P e^{-beta H}] = sum_k e^{-beta w_k} <u_k|P|u_k>
    return float(np.sum(np.exp(-beta * w) * np.einsum('ik,i,ik->k', U, proj, U)))


RULES = {
    'left-string, sigma-twist': dict(odd='left', cut='sigma'),
    'right-string, sigma-twist': dict(odd='right', cut='sigma'),
    'no-string(spin op), sigma-twist': dict(odd='none', cut='sigma'),
}

if __name__ == '__main__':
    rng = np.random.default_rng(7)
    out = []
    base = dict(t=1.0, V=0.4, mu=0.3, DD=2.0, DE=1.7, g=0.6, g2=0.5, g3=0.0,
                h0=0.35, h1=-0.45, e0=0.3, e1=0.25)
    cases = []
    for L in (4, 5):
        cases.append((L, 4, dict(base), 'full (D odd, E even, mobile, cross cut)'))
    for L in (4, 5, 6, 7):
        p = dict(base); cases.append((L, 3, p, 'D only, mobile'))
    for L in (5, 6):
        p = dict(base); p['h0'] = 0; p['h1'] = 0
        cases.append((L, 3, p, 'D only, STATIC'))
    for L in (5, 6):
        p = dict(base); p['g'] = 0
        cases.append((L, 3, p, 'g=0 control (no odd constituents)'))
    for L, letters, p, label in cases:
        B = build(L, p, letters)
        for beta in (0.7, 3.0):
            Zs = Z_of(H_spin(B), beta)
            row = dict(L=L, letters=letters, label=label, beta=beta, Z_spin=Zs)
            for name, rule in RULES.items():
                Zc = sum(Z_sector(H_claim(B, s, rule), B['Pc'], s, beta) for s in (+1, -1))
                row[name] = (Zc - Zs) / Zs
            out.append(row)
            print(L, letters, label, 'beta', beta, 'Z', '%.6g' % Zs,
                  ' '.join('%s: %.2e' % (k, row[k]) for k in RULES), flush=True)
    json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1)
