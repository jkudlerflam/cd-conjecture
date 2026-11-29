"""Search four remaining variables after imposing the exact trace constraint.

Reuses Team A's projective 3,4,5 homogeneous intersection in four variables.
The fifth physical variable is the coefficient of |W R1><W R1|. All
accepted reciprocal solutions are separately polished with 76-digit
arithmetic in the five original physical coordinates by the WR1 search.
"""

import argparse
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy import linalg

HERE = Path(__file__).resolve().parent
TEAM_A = HERE.parents[2] / 'd7_larger_n_20261129'
sys.path.insert(0, str(TEAM_A / 'inverse_search'))
sys.path.insert(0, str(HERE.parent / 'search'))
from inverse import coefficient_table, literal_diagnostics, operators
from partial import candidates
from follow import Model


def prepare(mass):
    n = 5
    high = Model(mass)
    transfer, old_basis = operators(n, float(mass))
    weights = 2/7*np.sin(np.pi*np.arange(1, 7)/7)**2
    physical_basis = np.concatenate((old_basis, [np.diag(weights[:5])]))
    trace = high.trace
    kernel = linalg.null_space(trace[None, :])
    assert kernel.shape == (5, 4)
    cancellation = np.linalg.norm(trace @ kernel)/np.linalg.norm(trace)
    assert cancellation < 5e-15
    reduced_basis = np.einsum('pj,pab->jab', kernel, physical_basis)
    powers, table = coefficient_table(transfer/float(high.scale), reduced_basis)
    zero_col = np.where(powers.sum(axis=1) == 0)[0][0]
    where = {tuple(m): i for i,m in enumerate(powers)}
    derivative = np.zeros((n, 4, len(powers)))
    eye = np.eye(4, dtype=int)
    for j, exponent in enumerate(powers):
        for l in np.flatnonzero(exponent):
            k = where[tuple(exponent-eye[l])]
            derivative[:, l, k] += exponent[l]*table[:n, j]
    def monomials(v):
        return np.prod(np.stack([v**k for k in range(n+1)], axis=1)[np.arange(4), powers], axis=1)
    reduced = SimpleNamespace(powers=powers, tab=table, dtab=derivative,
                              zero_col=zero_col, lead=table[n, zero_col],
                              scales=np.max(abs(table), axis=1), monomials=monomials)
    return reduced, high, kernel, transfer, physical_basis, cancellation


def chiral_splits(transfer, generators, real_controls):
    controls = np.asarray(real_controls, dtype=float)
    real_part = np.einsum('i,ijk->jk', controls, generators)
    scale = float(np.max(np.abs(transfer)))
    # Use just one imaginary quadrature on an existing LL or RR support.
    trials = []
    for side in (2,3):
        upper = np.triu(generators[side],1)
        imaginary = 1j*(upper-upper.T)
        for exponent in (12,11,10,9,8,7,6,5.5,5,4.5,4):
            addition = scale*10**(-exponent)
            obs = literal_diagnostics(transfer, real_part+addition*imaginary, samples=512)
            if obs['count'] == 10:
                trials.append(dict(side='kappaL' if side==2 else 'kappaR',
                                   magnitude=format(addition,'.16g'), **obs))
    return max(trials, key=lambda row: row['pair_chord'], default=None)


def run_mass(mass, seed):
    reduced, high, kernel, transfer, basis, cancel = prepare(mass)
    guesses, pencil = candidates(reduced, seed)
    records = []
    for guess in guesses:
        row = dict(reduced_guess=guess.tolist())
        try:
            polished = high.polish(kernel @ guess, target=0)
        except ArithmeticError as failure:
            row['decimal_status'] = str(failure)
        else:
            row['polished'] = polished
            row['chiral'] = chiral_splits(transfer, basis, polished['physical_real'])
        records.append(row)
    return dict(mass=mass, normalized_trace_kernel_residual=cancel, projective=pencil,
                recovered_real_guesses=len(guesses), branches=records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--masses', nargs='+', default=['2'])
    parser.add_argument('--seed', type=int, default=42905)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    report = dict(seed=args.seed, control_order=['mu','eta','Re(kappaL)','Re(kappaR)','zeta'],
                  real_target='F0=F1=F2=F4=0 and F3=F5. Fifth cosine is zero.',
                  masses=[])
    for mass in args.masses:
        result = run_mass(mass,args.seed)
        report['masses'].append(result)
        args.output.write_text(json.dumps(report,indent=2)+'\n')
        print(mass, result['recovered_real_guesses'],
              [b.get('chiral',{}).get('count') if b.get('chiral') else 0
               for b in result['branches']], flush=True)


if __name__=='__main__':
    main()
