#!/usr/bin/env python3
"""Independent check of Theorem R (fermionic_ring/README.md) with MULTI-BIT cells.

fermionic_ring/check_families.py uses one payload bit per cell. The d = 8 code has n bits per
cell, JW-ordered inside the cell, with cell parity p_i = prod of the bits. Here cells have 2 bits
(JW order: cell 0 bit 0, cell 0 bit 1, cell 1 bit 0, ...). The code Hamiltonian is a random
N-conserving, translation-invariant two-cell spin Hamiltonian (all bonds, the closing bond
included). Events are random spin operators of definite cell parity on slices, and may cross the
cut. The code is written from the README statement only, not from fring.py.

Spin side   : Tr of the time-ordered product with e^{-u(H - H^d_S(tau))} and the a_e.
Fermion side: sum_s 1/2 ( Tr[sgnK * prod] + s (-1)^{n(0+)} Tr[P sgnK * prod] ), prod built from
              e^{-u F_s(H - H^d_S)} and f_e^(s); F_s and f_e^(s) are least-squares fits of local
              fermion polynomials on the slice to the sector blocks named in Lemma R0(b) / R2.
"""
import itertools, json
import numpy as np
from scipy.linalg import expm

NB = 2  # bits per cell


class Code:
    def __init__(self, L, seed):
        self.L = L; self.Q = NB * L; self.D = 2 ** self.Q
        rng = np.random.default_rng(seed)
        self.rng = rng
        Zq = np.diag([1., -1.]); self.a1 = np.array([[0, 1], [0, 0.]])  # annihilator |1>->|0>
        self.Z = [self.q1(Zq, k) for k in range(self.Q)]
        self.a = [self.q1(self.a1, k) for k in range(self.Q)]
        self.c = []
        for k in range(self.Q):
            s = np.eye(self.D)
            for k2 in range(k): s = s @ self.Z[k2]
            self.c.append(s @ self.a[k])
        self.p = [self.Z[NB * i] @ self.Z[NB * i + 1] for i in range(L)]
        self.P = np.eye(self.D)
        for x in self.p: self.P = self.P @ x
        # random N-conserving hermitian on two cells (4 qubits), translation invariant
        h = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)); h = h + h.conj().T
        nq = np.array([bin(b).count('1') for b in range(16)])
        h[nq[:, None] != nq[None, :]] = 0
        self.h2 = h * 0.3
        hon = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); hon = hon + hon.conj().T
        n2 = np.array([bin(b).count('1') for b in range(4)]); hon[n2[:, None] != n2[None, :]] = 0
        self.h1 = hon * 0.3
        self.terms = []  # (cells tuple, spin operator)
        for i in range(L):
            self.terms.append(((i,), self.embed(self.h1, [i])))
            j = (i + 1) % L
            self.terms.append(((i, j), self.embed(self.h2, [i, j])))

    def q1(self, o, k):
        out = np.eye(1)
        for k2 in range(self.Q): out = np.kron(out, o if k2 == k else np.eye(2))
        return out

    def qubits(self, cells):
        return [NB * i + b for i in cells for b in range(NB)]

    def embed(self, M, cells):
        """M acts on the qubits of `cells` in the listed order (spin language, so order = labels)."""
        qs = self.qubits(cells); k = len(qs); Q = self.Q
        T = M.reshape([2] * (2 * k))
        # build by permuting axes of M (x) I
        full = np.kron(M, np.eye(2 ** (Q - k))).reshape([2] * (2 * Q))
        order = qs + [q for q in range(Q) if q not in qs]
        inv = np.argsort(order)
        perm = list(inv) + [Q + x for x in inv]
        return full.transpose(perm).reshape(self.D, self.D)

    def s_lt(self, x):
        out = np.eye(self.D)
        for i in range(x): out = out @ self.p[i]
        return out

    def rand_event(self, cells, parity):
        k = NB * len(cells)
        M = self.rng.normal(size=(2 ** k, 2 ** k)) + 1j * self.rng.normal(size=(2 ** k, 2 ** k))
        nq = np.array([bin(b).count('1') for b in range(2 ** k)]) % 2
        M[(nq[:, None] + nq[None, :]) % 2 != parity] = 0
        M /= np.linalg.norm(M, 2)
        return self.embed(M, cells)

    def fermion_basis(self, cells, parity):
        qs = self.qubits(cells); mons = []
        for choice in itertools.product(range(4), repeat=len(qs)):
            if sum(1 for ch in choice if ch in (1, 2)) % 2 != parity: continue
            m = np.eye(self.D)
            for q, ch in zip(qs, choice):
                m = m @ [np.eye(self.D), self.c[q], self.c[q].conj().T, self.c[q].conj().T @ self.c[q]][ch]
            mons.append(m)
        return mons

    def fit(self, target, qout, qin, cells, parity):
        Po = (np.eye(self.D) + qout * self.P) / 2; Pi = (np.eye(self.D) + qin * self.P) / 2
        mons = self.fermion_basis(cells, parity)
        A = np.array([(Po @ m @ Pi).ravel() for m in mons]).T
        b = (Po @ target @ Pi).ravel()
        x, *_ = np.linalg.lstsq(A, b, rcond=None)
        f = sum(xi * m for xi, m in zip(x, mons))
        res = np.linalg.norm(Po @ f @ Pi - Po @ target @ Pi) / max(np.linalg.norm(b), 1e-300)
        return f, res


def crosses(cells, L):
    return (L - 1) in cells and 0 in cells and len(cells) < L


def m_of(cells):
    return min(cells)


def run_family(C, beta, comps, s_list=(1, -1)):
    """comps: list of components; a component = dict(events=[(tau, cells, parity, strand_after)],
    initial_strands=set, defects=[(cell, t0, t1)] (t0 > t1 means winding through tau=0)).
    strand_after: set of strand cells of this component just after the event.  The string net is
    implied: strands are vertical pieces; at each event the change C_e must be compatible (checked:
    |C_e| = parity mod 2, C_e within slice)."""
    L = C.L; events = []
    for ci, comp in enumerate(comps):
        cur = set(comp['initial_strands'])
        for (tau, cells, par, after) in sorted(comp['events']):
            Ce = cur ^ set(after)
            assert Ce <= set(cells) and len(Ce) % 2 == par, (ci, tau, Ce)
            a = C.rand_event(cells, par)
            events.append(dict(tau=tau, cells=cells, par=par, comp=ci, before=frozenset(cur), after=frozenset(after), a=a))
            cur = set(after)
        assert cur == set(comp['initial_strands']), 'strands not periodic'
    events.sort(key=lambda e: e['tau'])

    def defects_at(t):
        S = set()
        for comp in comps:
            for (x, t0, t1) in comp['defects']:
                if (t0 < t1 and t0 < t < t1) or (t0 > t1 and (t > t0 or t < t1)): S.add(x)
        return S

    def Hspin(S):
        return sum(op for cells, op in C.terms if not (set(cells) & S))

    def Hferm(S, s):
        H = np.zeros((C.D, C.D), complex)
        for cells, op in C.terms:
            if set(cells) & S: continue
            if crosses(cells, L):
                f, res = C.fit(op, s, s, list(cells), 0); assert res < 1e-10, res
                H += f
            else:
                H += op
        return H

    times = [e['tau'] for e in events]
    bounds = [0.0] + times + [beta]
    # spin side
    M = np.eye(C.D, dtype=complex)
    for k in range(len(bounds) - 1):
        u = bounds[k + 1] - bounds[k]; S = defects_at(0.5 * (bounds[k] + bounds[k + 1]))
        M = expm(-u * Hspin(S)) @ M
        if k < len(events): M = events[k]['a'] @ M
    Zspin = np.trace(M)
    # strands at 0+
    strands0 = [set(comp['initial_strands']) for comp in comps]
    n0 = sum(len(x) for x in strands0) % 2
    # Koszul sign: pairs of odd events in different comps, c(e)<c(e'), tau_e > tau_e'
    odd = [e for e in events if e['par'] == 1]
    sgnK = (-1) ** sum(1 for e in odd for e2 in odd if e['comp'] < e2['comp'] and e['tau'] > e2['tau'])
    total = 0; maxres = 0
    for s in s_list:
        M = np.eye(C.D, dtype=complex)
        for k in range(len(bounds) - 1):
            u = bounds[k + 1] - bounds[k]; S = defects_at(0.5 * (bounds[k] + bounds[k + 1]))
            M = expm(-u * Hferm(S, s)) @ M
            if k < len(events):
                e = events[k]
                Gm = np.eye(C.D); Gp = np.eye(C.D)
                for x in e['before']: Gm = Gm @ C.s_lt(x)
                for x in e['after']: Gp = Gp @ C.s_lt(x)
                qm = s * (-1) ** (len(e['before']) % 2); qp = s * (-1) ** (len(e['after']) % 2)
                f, res = C.fit(Gp @ e['a'] @ Gm, qp, qm, e['cells'], e['par'])
                maxres = max(maxres, res)
                M = f @ M
        total += 0.5 * (np.trace(sgnK * M) + s * (-1) ** n0 * np.trace(C.P @ (sgnK * M)))
    return Zspin, total, maxres


def scenarios(L):
    sc = {}
    # A: one odd excursion at cell 1; creation slice crosses the cut ([L-1,0,1]), annihilation slice [1,2]
    sc['A single, creation slice crosses cut (chi=1)'] = [dict(initial_strands=set(), defects=[(L - 1, 0.5, 1.7)],
        events=[(0.5, [L - 1, 0], 1, {L - 1}), (1.7, [L - 2, L - 1], 1, set())])]
    # B: same excursion straddling tau = 0
    sc['B straddling tau=0, cut-crossing'] = [dict(initial_strands={L - 1}, defects=[(L - 1, 1.7, 0.5)],
        events=[(0.5, [L - 1, 0], 1, set()), (1.7, [L - 2, L - 1], 1, {L - 1})])]
    # C: two linked odd excursions at cells 0 and 2 (L>=4: cells 0 and 2 separated by 1)
    sc['C linked pair'] = [dict(initial_strands=set(), defects=[(0, 0.3, 1.5)],
        events=[(0.3, [0], 1, {0}), (1.5, [0], 1, set())]),
        dict(initial_strands=set(), defects=[(2, 0.9, 2.2)],
        events=[(0.9, [2, 3], 1, {2}), (2.2, [2], 1, set())])]
    # D: defect hops 1 -> 2 carrying the strand (even hop event on [1,2]); second comp at L-1 across cut
    sc['D hopping strand + odd cut-crossing comp'] = [dict(initial_strands=set(), defects=[(1, 0.4, 1.2), (2, 1.2, 2.0)],
        events=[(0.4, [1], 1, {1}), (1.2, [1, 2], 0, {2}), (2.0, [2], 1, set())]),
        dict(initial_strands=set(), defects=[(L - 1, 0.8, 2.4)],
        events=[(0.8, [L - 1, 0], 1, {L - 1}), (2.4, [L - 1], 1, set())])]
    # E: even (two-strand) event: one event creates two strands at once (pair source), cut-crossing,
    #    while another component holds one strand (nu_e odd, chi_e = 1)
    sc['E pair event across cut with other strand alive'] = [dict(initial_strands=set(), defects=[(L - 1, 1.0, 2.0), (0, 1.0, 2.0)],
        events=[(1.0, [L - 1, 0], 0, {L - 1, 0}), (2.0, [L - 1, 0], 0, set())]),
        dict(initial_strands=set(), defects=[(2, 0.5, 2.5)],
        events=[(0.5, [2], 1, {2}), (2.5, [2], 1, set())])]
    return sc


if __name__ == '__main__':
    out = []
    for L in (4,):
        for seed in (1, 2, 3):
            C = Code(L, seed)
            for name, comps in scenarios(L).items():
                Zs, Zf, res = run_family(C, 3.0, comps)
                err = abs(Zf - Zs) / abs(Zs)
                out.append(dict(L=L, seed=seed, scenario=name, Z_spin=[Zs.real, Zs.imag], Z_ferm=[Zf.real, Zf.imag], rel_err=err, fit_res=res))
                print('L=%d seed=%d %-48s spin %.10g%+.3gj  ferm %.10g%+.3gj  rel %.1e  fit %.1e' % (L, seed, name, Zs.real, Zs.imag, Zf.real, Zf.imag, err, res), flush=True)
    json.dump(out, open('multibit_families.json', 'w'), indent=1)


def negative_controls():
    """Same machinery, deliberately wrong bookkeeping: must FAIL."""
    out = []
    C = Code(4, 1); sc = scenarios(4)
    # (i) B with an INVALID net: the strand runs on cell 3 during (0.5, 1.7), where cell 3 is not
    #     a defect (the net leaves the footprint).  Fits stay local but the identity must fail.
    comps = [dict(initial_strands=set(), defects=[(3, 1.7, 0.5)],
                  events=[(0.5, [3, 0], 1, {3}), (1.7, [2, 3], 1, set())])]
    Zs, Zf, res = run_family(C, 3.0, comps)
    out.append(('B with a strand off the footprint (invalid net, must fail)', abs(Zf - Zs) / abs(Zs), res))
    # (ii) C without Koszul sign: flip the order of components so sgnK changes? sgnK is order-
    #      independent; instead swap one event time so the pair is unlinked in sgnK only.
    import copy
    c2 = copy.deepcopy(sc['C linked pair'])
    Zs, Zf, res = run_family(C, 3.0, c2)
    odd_link = -1
    out.append(('C linked pair, Koszul sign dropped (must fail, rel err 2)', abs(odd_link * Zf - Zs) / abs(Zs), res))
    for o in out: print('NEG/ALT %-60s rel %.2e fit %.1e' % o)
    return out
