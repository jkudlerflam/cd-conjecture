"""Independently assembled literal seven-state background-control bond.

Weak background coefficients are passed in physical energy units. Their
leading projection can be compared after dividing by tau=lambda² alpha⁴ g².
No marker, vacancy, or state outside LET is used.
"""
import numpy as np

LET = ('L0', 'L1', 'R0', 'R1', 'W', 'A', 'B')
IDX = {s: i for i, s in enumerate(LET)}
HEADS = ('W', 'A', 'B')
CHARGE = dict(L0=0, L1=2, R0=0, R1=2, W=0, A=-1, B=1)
d = len(LET)


def rules(p):
    out = []
    for a in (0, 1):
        for s in HEADS:
            out.append(((f'L{a}', s), (s, f'R{a}'),
                        -((-1)**a if s == 'A' else 1), 'walk'))
    out += [
        (('B', 'A'), ('W', 'W'), p.get('lam', 0.0), 'port'),
        (('A', 'B'), ('W', 'W'), -p.get('lam', 0.0), 'port'),
        (('B', 'R0'), ('A', 'R1'), p.get('g', 0.0), 'conversion'),
        (('L1', 'L0'), ('L0', 'L1'), p.get('kappaL', p.get('kappa', 0.0)), 'background'),
        (('R1', 'R0'), ('R0', 'R1'), p.get('kappaR', p.get('kappa', 0.0)), 'background'),
        # A diagonal unit must not be doubled by the h.c. convention.
        (('W', 'R1'), ('W', 'R1'), p.get('zeta', 0.0)/2, 'background'),
    ]
    return out


def onsite(p):
    out = np.zeros(d)
    for s in HEADS:
        out[IDX[s]] += p.get('nu', 0.0)
    for s in ('A', 'B'):
        out[IDX[s]] += p['Delta']
    out[IDX['L1']] += p.get('mu', 0.0)+p.get('eta', 0.0)
    out[IDX['R1']] += p.get('mu', 0.0)
    return out


def bond(p):
    w = np.zeros((d*d, d*d), complex)
    for o, i, amp, _ in rules(p):
        w[IDX[o[0]]*d+IDX[o[1]], IDX[i[0]]*d+IDX[i[1]]] += amp
    w += w.conj().T
    bad = np.zeros((d*d, d*d))
    for a in (0, 1):
        for b in (0, 1):
            i = IDX[f'L{a}']*d+IDX[f'R{b}']
            bad[i, i] = 1
    return w, onsite(p), bad


def full_bond(p):
    w, o, bad = bond(p)
    return w+0.5*(np.kron(np.diag(o), np.eye(d))+np.kron(np.eye(d), np.diag(o)))+p.get('K', 0.0)*bad


def local_checks(p):
    w, _, _ = bond(p)
    q = np.array([CHARGE[s] for s in LET])
    q2 = (q[:, None]+q[None, :]).reshape(-1)
    violations = 0
    def bad(a, b):
        return int(LET[a].startswith('L') and LET[b].startswith('R'))
    for r, c in zip(*np.nonzero(w)):
        a, b, x, y = r//d, r%d, c//d, c%d
        for l in range(d):
            for rr in range(d):
                before = bad(l, x)+bad(x, y)+bad(y, rr)
                after = bad(l, a)+bad(a, b)+bad(b, rr)
                violations += int(before != after)
    return dict(d=d, hermiticity_max=float(abs(w-w.conj().T).max()),
                charge_commutator_max=float(abs(w*(q2[:, None]-q2[None, :])).max()),
                forbidden_count_violations=violations,
                literal_hermitian_transitions=int(np.count_nonzero(np.triu(w, 1))),
                directed_offdiagonal_matrix_units=int(np.count_nonzero(w-np.diag(np.diag(w)))),
                extra_diagonal_bond_matrix_units=int(np.count_nonzero(np.diag(w))))
