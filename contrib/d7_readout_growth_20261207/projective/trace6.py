"""Trace-free projective search for the sixth harmonic at six payload bits.

At fixed mass eliminate one of the five *physical* real controls by imposing
F5=det(T) Tr(T^-1 M)=0.  The other four controls solve F4=F3=F2=F1=0.
The homogeneous direction has a cubic, quartic and quintic constraint.  The
remaining constant harmonic F0 is used to bracket a mass for a pure T6.
All reported projective roots and brackets are floating search candidates.
"""

import argparse
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
from scipy import linalg, optimize


HERE = Path(__file__).resolve().parent
TEAM_A = HERE.parents[1] / "d7_larger_n_20261129" / "inverse_search"
sys.path.insert(0, str(TEAM_A))
from inverse import coefficient_table, operators
from partial import candidates


def make_problem(mass):
    n = 6
    transfer, existing = operators(n, mass)
    weights = 2 / 8 * np.sin(np.pi * np.arange(1, 8) / 8)**2
    basis = np.concatenate((existing, [np.diag(weights[:n])]))
    scale = linalg.norm(transfer, 2)
    t = transfer / scale
    normal = np.einsum('ji,pij->p', linalg.inv(t), basis)
    kernel = linalg.null_space(normal[None, :])
    reduced_basis = np.einsum('pj,pab->jab', kernel, basis)
    powers, full = coefficient_table(t, reduced_basis)
    zero_col = np.flatnonzero(powers.sum(axis=1) == 0).item()

    # partial.candidates enforces tab[3](q)=lead, tab[0:3](q)=0.
    # Here tab[0:4] is F1,F2,F3,F4 and the desired level is zero.
    table = full[1:5]
    derivative = np.zeros((4, 4, len(powers)))
    where = {tuple(m): i for i, m in enumerate(powers)}
    eye = np.eye(4, dtype=int)
    for i, m in enumerate(powers):
        for j in np.flatnonzero(m):
            derivative[:, j, where[tuple(m-eye[j])]] += m[j]*table[:, i]

    def monomials(v):
        vs = np.ones((4, n+1))
        vs[:, 1:] = np.cumprod(np.broadcast_to(v[:, None], (4, n)), axis=1)
        return np.prod(vs[np.arange(4), powers], axis=1)

    reduced = SimpleNamespace(powers=powers, tab=table, scales=np.max(abs(table), axis=1),
                              zero_col=zero_col, lead=0., dtab=derivative, monomials=monomials)
    return reduced, full, kernel, scale


def scan_mass(mass, seed):
    reduced, full, kernel, scale = make_problem(mass)
    guesses, info = candidates(reduced, seed)
    rows = []
    for guess in guesses:
        x = kernel @ guess
        # F0 is even under global sign reversal. Store one representative.
        x *= np.sign(x[np.argmax(abs(x))])
        fs = full @ reduced.monomials(guess)
        error = max(abs(fs[1:5]) / reduced.scales)
        rows.append(dict(normalized=x.tolist(), physical=(scale*x).tolist(), f0=float(fs[0]),
                         f0_over_detT=float(fs[0]/fs[-1]), equation_error=float(error)))
    rows.sort(key=lambda row: tuple(row['normalized']))
    return dict(mass=mass, hopping_norm=scale, projective=info, branches=rows)


def candidate_brackets(left, right):
    if not left['branches'] or not right['branches']:
        return []
    a = np.array([r['normalized'] for r in left['branches']])
    b = np.array([r['normalized'] for r in right['branches']])
    an, bn = linalg.norm(a, axis=1), linalg.norm(b, axis=1)
    overlap = (a/an[:, None]) @ (b/bn[:, None]).T
    sign = np.where(overlap >= 0, 1., -1.)
    cost = (linalg.norm(a[:, None, :]-sign[:, :, None]*b, axis=2)/(1+an[:, None]+bn))
    ixs, jxs = optimize.linear_sum_assignment(cost)
    hits = []
    for i, j in zip(ixs, jxs):
        rb = right['branches'][j]
        la = left['branches'][i]
        if abs(overlap[i, j]) < .965 or cost[i, j] > .16 or rb['f0']*la['f0'] >= 0:
            continue
        fraction = la['f0']/(la['f0']-rb['f0'])
        mass = (1-fraction)*left['mass']+fraction*right['mass']
        # For a seed only, interpolate logarithmically in the positive hopping
        # scale. F0 has degree six and can vary quickly with carrier mass.
        scale = left['hopping_norm']**(1-fraction)*right['hopping_norm']**fraction
        x = (1-fraction)*a[i]+fraction*sign[i, j]*b[j]
        hits.append(dict(left=[left['mass'], int(i)], right=[right['mass'], int(j)],
                         direction_overlap=float(abs(overlap[i, j])), cost=float(cost[i, j]),
                         guess_mass=mass, guess_physical=(scale*x).tolist()))
    return hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--masses', nargs='+', type=float, required=True)
    parser.add_argument('--seed', type=int, default=127561)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    report = dict(n=6, seed=args.seed, controls=['mu','eta','real_LL','real_RR','WR1'],
                  equations='F5(trace)=F4=F3=F2=F1=0; scan F0 for signs',
                  masses=[], candidate_brackets=[])
    for mass in sorted(set(args.masses)):
        row = scan_mass(mass, args.seed)
        if report['masses']:
            report['candidate_brackets'].extend(candidate_brackets(report['masses'][-1], row))
        report['masses'].append(row)
        args.output.write_text(json.dumps(report, indent=1)+'\n')
        print(mass, len(row['branches']), len(report['candidate_brackets']), flush=True)


if __name__ == '__main__':
    main()
