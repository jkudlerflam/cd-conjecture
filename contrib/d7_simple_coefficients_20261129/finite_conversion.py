"""Two-cell coefficient at order lambda^2, exact in the active conversion g.

The input fields/swaps are multiples of P=lambda^2 g^2. Report matrices
and slow-mode comparisons in tau=P times the squared endpoint probability.
The physical backgrounds contribute linearly at this order in lambda.
"""
import argparse
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'unbounded_smaller_d_20261128' / 'candidate_checks'))
import full_fock7 as seven

literal = seven.literal


def physical_code(n, delta):
    states, ops, leaks = literal.assemble(n, dict(Delta=delta, lam=1, g=1))
    assert not leaks
    vac = [i for i, s in enumerate(states) if s[1] == ('W', 'W')]
    active = [i for i, s in enumerate(states) if 'W' not in s[1]]
    bits = list(product((0, 1), repeat=2*n))
    index = {b:i for i, b in enumerate(bits)}
    v = np.sqrt(2/(n+2)) * np.sin(np.pi * np.arange(1, n+2)/(n+2))
    code = np.zeros((len(vac), len(bits)))
    for row, i in enumerate(vac):
        j, k = states[i][2]
        code[row, index[states[i][3]]] = v[j] * v[k]
    energy = -4*np.cos(np.pi/(n+2))
    assert np.max(abs(code.T @ code - np.eye(len(bits)))) < 1e-13
    assert np.max(abs(ops['H0'][vac][:,vac] @ code - energy*code)) < 1e-13
    gap = (ops['H0'][active][:,active] - energy*sparse.eye(len(active))).tocsc()
    c = ops['C'][active][:,active].tocsc()
    source = ops['V'][active][:,vac] @ code
    return bits, gap, c, source, float(v[0]**4), len(states)


def projected_fields(n, vector):
    controls = seven.background_projection(n)
    ul, ur, lr, li, rr, ri = vector
    coeffs = {'mu':ur, 'eta':ul-ur, 'kappaL':lr, 'kappaL_imag':li,
              'kappaR':rr, 'kappaR_imag':ri}
    m = np.zeros((n,n), complex)
    for key, coeff in coeffs.items():
        check = controls[key]
        assert check['leakage_count'] == 0 and check['full_fock_residual'] < 1e-13
        h = check['one_particle']
        m += coeff * (np.asarray(h['real']) + 1j*np.asarray(h['imag']))
    return m


def crossings(m, t):
    z = literal.roots(m, t)
    on = abs(abs(z)-1) < 1e-7
    angles = sorted(np.angle(z[on]))
    velocities, residuals = [], []
    for k in angles:
        u = np.exp(1j*k)
        vals, vecs = np.linalg.eigh(m + u*t + (u*t).conj().T)
        j = np.argmin(abs(vals))
        slope = vecs[:,j].conj() @ (1j*(u*t-(u*t).conj().T)) @ vecs[:,j]
        velocities.append(float(slope.real))
        residuals.append(float(abs(vals[j])))
    sums = [np.exp(1j*(x+y)) for x,y in combinations_with_replacement(angles,2)]
    return dict(unit_roots=len(angles), momenta=angles, slopes=velocities,
                min_slope=min(map(abs,velocities), default=None),
                min_pair_chord=min((abs(x-y) for i,x in enumerate(sums) for y in sums[:i]), default=None),
                root_moduli=sorted(abs(z)), max_root_residual=max(residuals, default=None))


def analyse(case):
    n, delta, scale, raw = case
    bits, a, c, s, w2, size = physical_code(n, float(Fraction(delta)))
    background = projected_fields(n, [float(Fraction(scale)*Fraction(x)) for x in raw]) / w2
    free_solve = splu(a)
    x0 = free_solve.solve(s)
    y1 = c @ x0
    x1 = free_solve.solve(y1)
    y2 = c @ x1
    leading = -(y1.T @ x1)/w2
    h2, const2 = literal.one_particle(leading, bits)
    err = lambda x: float(np.max(abs(x)))
    opnorm = lambda x: float(np.linalg.norm(x,2))
    h0 = -(s.T @ x0)
    m = background + h2[:n,:n] + h2[n:,n:]
    t = h2[:n,n:]
    base = crossings(m,t)
    assert base['unit_roots'] == 2*n and base['max_root_residual'] < 1e-10
    records = []
    for denominator in (32, 128, 512, 2048):
        g = 1/denominator
        assert g < float(Fraction(delta))
        ag = (a + g*c).tocsc()
        factor = splu(ag)
        # Symmetric resolvent identity twice. Odd source contractions vanish
        # by the head labels. This evaluates an O(g^2) normalized correction
        # without subtracting the O(1) vacuum or the leading quadratic.
        x2g = factor.solve(y2)
        correction = -g*g * (y2.T @ x2g) / w2
        delta_h, const = literal.one_particle(correction, bits)
        dm = delta_h[:n,:n]+delta_h[n:,n:]
        dt = delta_h[:n,n:]
        remainder = correction-literal.jw_lift(delta_h,const,bits)
        records.append(dict(
            g=f'1/{denominator}', solve_residual=err(ag@x2g-y2),
            direct_unnormalized_Feshbach_residual=err(
                -s.T@factor.solve(s) - (h0 + g*g*w2*(leading+correction))),
            nonquadratic_two_cell_norm=opnorm(remainder),
            nonquadratic_over_leading_slow_slope=opnorm(remainder)/base['min_slope'],
            quadratic_symbol_shift_upper=opnorm(dm)+2*opnorm(dt),
            quadratic_part=crossings(m+dm,t+dt)))
    return dict(input=case, physical_word_count=size, two_cell_fock_states=len(bits), w2=w2,
                scalar_h0_residual=err(h0 - h0[0,0]*np.eye(len(bits))),
                odd_source_max=max(err(x0.T@y1),err(x1.T@y2)),
                free_solve_residual=max(err(a@x0-s),err(a@x1-y1)),
                leading_full_fock_residual=err(leading-literal.jw_lift(h2,const2,bits)),
                leading_hopping=t.real.tolist(), leading=base, finite=records)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True, type=Path)
    args = ap.parse_args()
    cases = json.loads((HERE/'finite_inputs.json').read_text())
    result = {name: analyse(case) for name,case in cases.items()}
    for name, row in result.items():
        assert row['leading_full_fock_residual'] < 1e-10
        for point in row['finite']:
            assert point['solve_residual'] < 1e-10
            assert point['direct_unnormalized_Feshbach_residual'] < 1e-12
        print(name, [(x['g'], x['quadratic_part']['unit_roots'],
                      x['nonquadratic_over_leading_slow_slope']) for x in row['finite']], flush=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    main()
