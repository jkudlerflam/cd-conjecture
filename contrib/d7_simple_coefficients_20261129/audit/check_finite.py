"""Independent finite-g check in physical charge 0 and 2 sectors.

Schur-complement the AB/BA versus AA/BB species blocks. Largest
individual block is 256 by 256. The auditor's leading certificates are
separate and exact. This file needs NumPy and SciPy.
"""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from certify import clock, physical_background
from quadratic_field import approximate


def physical_blocks(n, mass, npayload):
    charge = {'A': -1, 'B': 1}
    bits = [b for b in range(1 << (2*n)) if b.bit_count() == npayload]
    by_species = [[], []]
    for heads in product('AB', repeat=2):
        states = by_species[heads[0] == heads[1]]
        for b in range(1 << (2*n)):
            if 2*b.bit_count()+sum(charge[s] for s in heads) == 2*npayload:
                states.extend((heads, b, p) for p in product(range(n+1), repeat=2))
    indices = [{s: i for i, s in enumerate(states)} for states in by_species]
    walks = [2*mass*np.eye(len(states)) for states in by_species]
    source = np.zeros((len(by_species[0]), len(bits)))
    conversion = np.zeros((len(by_species[1]),len(by_species[0])))
    for block, states in enumerate(by_species):
        for j, (heads, b, pos) in enumerate(states):
            if block == 0 and pos == (n, 0):
                source[j,bits.index(b)] = 1 if heads == ('B', 'A') else -1
            for cell, (h, p) in enumerate(zip(heads, pos)):
                if p == n:
                    continue
                mask = 1 << (cell*n+p)
                next_pos = list(pos)
                next_pos[cell] += 1
                i = indices[block][heads, b, tuple(next_pos)]
                walks[block][i,j] = walks[block][j,i] = 1 if h == 'A' and (b & mask) else -1
                if block == 0 and (h == 'A') == bool(b & mask):
                    out = list(heads)
                    out[cell] = 'B' if h == 'A' else 'A'
                    i = indices[1][tuple(out), b ^ mask, pos]
                    conversion[i,j] = 1
    even = cho_factor(walks[0])
    rhs = conversion @ cho_solve(even, source)
    update = conversion @ cho_solve(even, conversion.T)
    return walks[1], update, rhs, len(by_species[0]), len(by_species[1])


def schur_coefficient(block, g):
    odd, update, rhs, _, _ = block
    schur = odd-g*g*update
    solution = cho_solve(cho_factor(schur), rhs)
    # The physical source is w0 times this bare corner; units tau already
    # absorb w0^2. The exact Schur identity factors out g^2 analytically.
    return -rhs.T@solution, float(np.max(abs(schur@solution-rhs)))


def spectrum(m, t):
    # F(z)=z^n det(H), degree 2n. Recover its coefficients by Fourier
    # summation and find roots of the ordinary scalar polynomial.
    n = len(t)
    z = np.exp(2j*np.pi*np.arange(32)/32)
    f = z**n*np.linalg.det(m+z[:,None,None]*t+z[:,None,None].conjugate()*t.T)
    coeff = np.fft.fft(f)/len(z)
    roots = np.polynomial.polynomial.polyroots(coeff[:2*n+1])
    circle = sorted(np.angle(r) for r in roots if abs(abs(r)-1) < 1e-6)
    high = np.max(abs(coeff[2*n+1:])) / np.max(abs(coeff[:2*n+1]))
    return circle, float(high)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ias_json', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    src = Path(__file__).resolve().parent
    definitions = json.loads((src/'candidates.json').read_text())
    certificates = {row['seed']: row for row in json.loads((src/'roots.json').read_text())}
    data = json.loads(args.ias_json.read_text())
    checks = {}
    for name, row in data.items():
        key = 'small_integers_n3' if name=='compact_integer_n3' else name
        cert = certificates[key]
        n, delta, scale, controls = row['input']
        offset, weights = clock(n)
        w2 = approximate(weights[0]**2)
        assert abs(w2-row['w2']) < 1e-15
        assert n == cert['n'] and Q(delta) == Q(cert['delta'])
        own = definitions[key]
        own_scale = Q(own.get('scale', 1))
        if own['unit'] == 'tau':
            assert n == 2
            own_scale /= 16
        own_values = [*own['fields'], *own['swaps'][0], *own['swaps'][1]]
        assert [own_scale*Q(c) for c in own_values] == [Q(scale)*Q(c) for c in controls]
        values = [Q(scale)*Q(c) for c in controls]
        onsite, _ = physical_background(n, weights, dict(zip('LR', values[:2])),
            {'L': values[2:4], 'R': values[4:6]})
        m0 = np.array([[complex(approximate(a),approximate(b))/w2 for a,b in r] for r in onsite])
        blocks = [physical_blocks(n, approximate(offset)+float(Q(delta)), i) for i in (0,1)]
        exact_angles = [r['k'] for r in cert['roots']]
        exact_slopes = [r['slope_tau'] for r in cert['roots']]
        lead = row['leading']
        angle_error = max(abs(a-b) for a,b in zip(exact_angles, lead['momenta'], strict=True))
        slope_error = max(abs(a-b) for a,b in zip(exact_slopes, lead['slopes'], strict=True))
        hopping_error = float(np.max(abs(np.array(cert['hopping_tau'])-np.array(row['leading_hopping']))))
        assert angle_error < 1e-7 and slope_error < 1e-10 and hopping_error < 1e-12
        finite = []
        for record in row['finite']:
            g = float(Q(record['g']))
            (vac, err0), (one, err1) = [schur_coefficient(b,g) for b in blocks]
            h = one-vac[0,0]*np.eye(2*n)
            m, t = m0+h[:n,:n]+h[n:,n:], h[:n,n:]
            ks, high = spectrum(m,t)
            other = record['quadratic_part']
            assert len(ks) == other['unit_roots'] and max(err0,err1)<1e-11
            difference = max((abs(a-b) for a,b in zip(ks,other['momenta'], strict=True)),default=0.0)
            assert difference < 1e-7
            finite.append(dict(g=record['g'], independent_ordinary_polynomial_root_count=len(ks),
                max_momentum_difference=difference, max_schur_residual=max(err0,err1),
                relative_off_degree_Fourier_residual=high,
                IAS_full_Fock_nonquadratic_norm_over_slow_slope=record['nonquadratic_over_leading_slow_slope']))
        checks[name] = dict(leading_hopping_max_error=hopping_error,
            leading_angle_max_error=angle_error,leading_slope_max_error=slope_error,
            IAS_leading_full_Fock_lift_residual=row['leading_full_fock_residual'],
            physical_charge_sector_dimensions=[b[-2]+b[-1] for b in blocks],finite=finite)
    out = dict(ias_output_sha256=sha256(args.ias_json.read_bytes()).hexdigest(), cases=checks)
    text = json.dumps(out,indent=2)+'\n'
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end='')


if __name__ == '__main__':
    main()
