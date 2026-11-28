"""Independent literal full-Fock and background-projection checks for d=7.

Reuses matrix-assembly machinery, never the scalar coefficient formula.
The seven-state basis and all rules are supplied by bond7_background.py.
"""
import argparse
import itertools
import json
from pathlib import Path
import time
import numpy as np
import scipy.sparse as sp
import full_fock8 as literal
import bond7_background as bond

literal.bond = bond


def background_projection(n):
    """Project each actual physical control on every payload Fock state."""
    cw = [s for s in literal.cell_words(n) if s[1] == 'W']
    states = [s[0] for s in cw]
    index = {s: i for i, s in enumerate(states)}
    bitlist = list(itertools.product((0, 1), repeat=n))
    bidx = {b: i for i, b in enumerate(bitlist)}
    w = (2/(n+2))*np.sin(np.pi*(np.arange(n+1)+1)/(n+2))**2
    P = np.zeros((len(states), 2**n))
    for i, s in enumerate(cw):
        P[i, bidx[s[3]]] = np.sqrt(w[s[2]])
    expected = {
        'mu': np.eye(n), 'eta': np.diag([sum(w[i+1:]) for i in range(n)]),
        'zeta': np.diag(w[:n]),
        'kappaL': np.zeros((n, n), complex), 'kappaR': np.zeros((n, n), complex),
    }
    for i in range(n-1):
        expected['kappaL'][i, i+1] = expected['kappaL'][i+1, i] = sum(w[i+2:])
        expected['kappaR'][i, i+1] = expected['kappaR'][i+1, i] = sum(w[:i+1])
    expected['kappaL_imag'] = 1j*(np.triu(expected['kappaL'], 1)-np.tril(expected['kappaL'], -1))
    expected['kappaR_imag'] = 1j*(np.triu(expected['kappaR'], 1)-np.tril(expected['kappaR'], -1))
    output = {}
    for control in expected:
        p = dict(Delta=0, mu=0, eta=0, zeta=0, kappaL=0, kappaR=0)
        p[control.removesuffix('_imag')] = 1j if control.endswith('_imag') else 1.0
        onsite = bond.onsite(p)
        # Only the background rules, with no walkers, enter this projection.
        local = [r for r in bond.rules(p) if r[3] == 'background' and r[2]]
        H = np.zeros((len(states),)*2, complex)
        leaks = 0
        for col, word in enumerate(states):
            H[col, col] = sum(onsite[x] for x in word)
            for site in range(n):
                for out, inp, amp, _ in local:
                    o, ii = tuple(bond.IDX[x] for x in out), tuple(bond.IDX[x] for x in inp)
                    for oo, cc, a in ((o, ii, amp), (ii, o, np.conj(amp))):
                        if word[site:site+2] != cc:
                            continue
                        new = word[:site]+oo+word[site+2:]
                        row = index.get(new)
                        if row is None:
                            leaks += 1
                        else:
                            H[row, col] += a
        projected = P.conj().T@H@P
        target = literal.jw_lift(expected[control], 0, bitlist)
        output[control] = dict(full_fock_residual=float(abs(projected-target).max()),
                               leakage_count=leaks,
                               one_particle=literal.complex_json(expected[control]))
    return output


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', nargs='+', type=int, default=[1])
    ap.add_argument('--mass', type=float, default=2.0)
    ap.add_argument('--output', type=Path)
    args = ap.parse_args()
    results = []
    for n in args.n:
        p = dict(Delta=args.mass-2*np.cos(np.pi/(n+2)), lam=1, g=1)
        r = literal.analyse(n, p)
        alpha4 = ((2/(n+2))*np.sin(np.pi/(n+2))**2)**2
        r['alpha4'] = alpha4
        r['T_divided_by_alpha4'] = {k: (np.asarray(v)/alpha4).tolist() for k, v in r['T'].items()}
        if n == 2:
            # Independent exact scalar output supplied by compression_rules.
            texact = np.array([[-4071/1404928, -1367/702464],
                               [-12343/702464, -9/1024]])
            tactual = np.asarray(r['T']['real'])+1j*np.asarray(r['T']['imag'])
            r['exact_seed_T_match_residual'] = float(abs(tactual/alpha4-texact).max())
        checkp = dict(p, mu=.17, eta=.23, zeta=.19, kappaL=.31+.07j, kappaR=.37-.11j)
        record = dict(local=bond.local_checks(checkp), two_cell=r,
                      physical_background_projection=background_projection(n))
        results.append(record)
        print(json.dumps({k: v for k, v in r.items()
                          if k not in ('mu', 'T', 'h4_quartic', 'quartic_pairs', 'T_divided_by_alpha4')}, sort_keys=True), flush=True)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(results, indent=2)+'\n')


if __name__ == '__main__':
    main()
