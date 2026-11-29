"""High-precision exact-in-g, second-order-in-port physical Fock coefficient.

No carrier formula, whitening, or single-particle truncation is used.  The
charged one-cell Hamiltonian is rebuilt from literal transition rules and
diagonalized in exact charge sectors.  The two-cell resolvent is its exact
Kronecker sum.  Matrix subtraction is done before conversion to float.

This is a finite-order effective operator, not a finite-lambda spectrum.
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
from pathlib import Path
import time

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import mpmath as mp
import numpy as np
import scipy.linalg as la


POINTS = {
    'resolvable': dict(n=2, q='0.5', w='0.8', D='1', Delta='0.5',
                       g='0.1', td='0.01', chi='0.0000000025'),
    'team_c': dict(n=2, q='0.21', w='0.4', D='8', Delta='3',
                  g='0.13', td='0.000015625', epsilon='0.00000001'),
    'baseline': dict(n=2, q='0.21', w='0.4', D='2', Delta='3',
                    g='0.13', td='0.08', chi='0.2'),
}


def dense(A):
    return np.array(A.tolist(), dtype=complex)


def matrix_record(A):
    return {'real': [[mp.nstr(mp.re(x), mp.mp.dps) for x in row]
                     for row in A.tolist()],
            'imaginary': [[mp.nstr(mp.im(x), mp.mp.dps) for x in row]
                          for row in A.tolist()]}


def clock(n, q):
    H = mp.matrix(n+1)
    H[0, 0] = -1
    for j in range(n):
        H[j, j+1] = H[j+1, j] = -q
    e, U = mp.eigsy(H)
    v = U[:, 0]
    if v[0] < 0:
        v *= -1
    gamma = [sum(v[j]**2 for j in range(i+1, n+1)) for i in range(n)]
    return e[0], v, gamma


def charged_cell(p, ev):
    n = p['n']
    states = [(h, j, b) for h in ('A', 'B', 'XA', 'XB')
              for j in range(n+1) for b in itertools.product((0, 1), repeat=n)]
    index = {s: k for k, s in enumerate(states)}
    charges = [2*sum(b)+(-1 if h in ('A', 'XA') else 1) for h, j, b in states]
    H = mp.matrix(len(states))

    def hop(source, target, value):
        i, j = index[target], index[source]
        H[i, j] += value
        H[j, i] += mp.conj(value)

    for s in states:
        h, j, bits = s
        express = h.startswith('X')
        species = h[-1]
        H[index[s], index[s]] = p['Delta']-ev+(p['D'] if express else 0)
        if j < n:
            z = (-1)**bits[j] if species == 'A' else 1
            phase = mp.pi/(2*n) if express and species == 'A' else 0
            hop(s, (h, j+1, bits), -z*(mp.exp(1j*phase) if express else p['w']))
        if h in ('A', 'B') and j == 0:
            hop(s, ('X'+h, j, bits), -1)
        if h in ('A', 'B') and j == n:
            psi = mp.pi if h == 'A' else mp.pi/2
            hop(s, ('X'+h, j, bits), -p['td']*mp.exp(1j*psi))
        if h == 'A' and j < n and bits[j]:
            target = list(bits)
            target[j] = 0
            hop(s, ('B', j, tuple(target)), p['g'])

    records = []
    residual = mp.mpf(0)
    orthogonal = mp.mpf(0)
    for charge in sorted(set(charges)):
        indices = [j for j, value in enumerate(charges) if value == charge]
        block = mp.matrix([[H[i, j] for j in indices] for i in indices])
        eigenvalues, vectors = mp.eighe(block)
        residual = max(residual, mp.norm(block*vectors-vectors*mp.diag(eigenvalues)))
        orthogonal = max(orthogonal, mp.norm(vectors.H*vectors-mp.eye(len(indices))))
        for col, energy in enumerate(eigenvalues):
            vector = {index: vectors[row, col] for row, index in enumerate(indices)}
            records.append((charge, energy, vector))
    return states, index, H, records, residual, orthogonal


def coefficient(raw_params):
    p = {k: (int(v) if k == 'n' else mp.mpf(v)) for k, v in raw_params.items()}
    n = p['n']
    ev, v, gamma = clock(n, p['q'])
    # mpmath matrices do not implement Python's negative-index convention.
    # The physical endpoint is the explicit clock coordinate n.
    zeta = (v[0]*v[n])**2
    assert zeta > 0, 'The physical clock endpoint visibility must be positive.'
    if 'chi' not in p:
        p['chi'] = p['g']**2*zeta*p['D']**(-2*n-2)*p['epsilon']/p['q']**2
    states, idx, H, eigen, residual, orthogonal = charged_cell(p, ev)
    bits = list(itertools.product((0, 1), repeat=2*n))
    K2 = mp.matrix(len(bits))
    max_solve = mp.mpf(0)
    phase_a, phase_b = mp.exp(-1j*mp.pi/4), mp.exp(1j*mp.pi/4)
    for number in range(2*n+1):
        columns = [i for i, bit in enumerate(bits) if sum(bit) == number]
        for qa, ea, ua in eigen:
            for qb, eb, ub in eigen:
                if qa+qb != 2*number:
                    continue
                source = []
                for col in columns:
                    left, right = bits[col][:n], bits[col][n:]
                    a = mp.conj(ua.get(idx['XA', n, left], 0))*mp.conj(ub.get(idx['B', 0, right], 0))
                    b = mp.conj(ua.get(idx['XB', n, left], 0))*mp.conj(ub.get(idx['A', 0, right], 0))
                    source.append(v[0]*v[n]*(phase_a*a+phase_b*b))
                denominator = ea+eb
                for i, row in enumerate(columns):
                    for j, col in enumerate(columns):
                        K2[row, col] -= mp.conj(source[i])*source[j]/denominator
                max_solve = max(max_solve, max((abs(x) for x in source), default=0)/abs(denominator))
    assert max_solve > 0, 'The literal port must have a nonzero physical source.'
    assert mp.norm(K2) > 0, 'A nonzero port source gives a nonzero K2.'
    return p, K2, bits, dict(clock_energy=ev, gamma=gamma, zeta=zeta,
        charged_cell_gap=min(x[1] for x in eigen),
        eigensystem_residual=residual, orthogonality_residual=orthogonal,
        hermiticity_residual=mp.norm(K2-K2.H),
        maximum_resolved_source_amplitude=max_solve)


def fock_decompose(K2, bits):
    """Subtract in arbitrary precision, using ordinary ordered CAR signs."""
    modes = len(bits[0]); size = len(bits); index = {b: i for i, b in enumerate(bits)}
    zero = index[(0,)*modes]
    one = [index[tuple(int(j == i) for j in range(modes))] for i in range(modes)]
    scalar = K2[zero, zero]
    h = mp.matrix([[K2[i, j]-scalar*(a == b) for b, j in enumerate(one)]
                   for a, i in enumerate(one)])
    lift = scalar*mp.eye(size)

    def apply(bit, operations):
        state = list(bit); sign = 1
        for position, creation in operations:
            if state[position] == creation:
                return None
            sign *= (-1)**sum(state[:position])
            state[position] = int(creation)
        return index[tuple(state)], sign

    for col, bit in enumerate(bits):
        for i, j in itertools.product(range(modes), repeat=2):
            result = apply(bit, [(j, False), (i, True)])
            if result is not None:
                row, sign = result; lift[row, col] += sign*h[i, j]
    nonquadratic = K2-lift
    pairs = list(itertools.combinations(range(modes), 2))
    two = [index[tuple(int(j in pair) for j in range(modes))] for pair in pairs]
    quartic = mp.matrix([[nonquadratic[i, j] for j in two] for i in two])
    quartic_lift = mp.matrix(size)
    for col, bit in enumerate(bits):
        for a, (i, j) in enumerate(pairs):
            for b, (k, l) in enumerate(pairs):
                result = apply(bit, [(k, False), (l, False), (j, True), (i, True)])
                if result is not None:
                    row, sign = result; quartic_lift[row, col] += sign*quartic[a, b]
    return dict(scalar=scalar, quadratic=h, quadratic_lift=lift-scalar*mp.eye(size),
                quartic=quartic, quartic_lift=quartic_lift,
                higher=nonquadratic-quartic_lift, nonquadratic=nonquadratic,
                pair_indices=pairs)


def symbol(T, M):
    """Well-scaled polynomial pencil; velocities use physical flavour norm."""
    T, M = np.asarray(T), np.asarray(M)
    n = len(T); scale = max(la.norm(T, 2), la.norm(M, 2))
    assert np.isfinite(scale) and scale > 0, 'The symbol cannot be scaled by zero or NaN.'
    A = np.block([[-M/scale, -T.conj().T/scale], [np.eye(n), np.zeros((n, n))]])
    B = la.block_diag(T/scale, np.eye(n))
    zs = la.eigvals(A, B)
    records = []
    for z in sorted(zs, key=np.angle):
        if abs(abs(z)-1) > 1e-7:
            continue
        k = float(np.angle(z))
        H = T*np.exp(1j*k)+T.conj().T*np.exp(-1j*k)+M
        e, U = la.eigh(H/scale); u = U[:, np.argmin(abs(e))]
        velocity = np.vdot(u, (1j*T*np.exp(1j*k)-1j*T.conj().T*np.exp(-1j*k))@u).real
        records.append(dict(k=k, slope_per_lambda_squared=float(velocity),
            physical_null_residual=float(la.norm(H@u)),
            eigenvector={'real': u.real.tolist(), 'imaginary': u.imag.tolist()}))
    angles = [r['k'] for r in records]
    wrap = lambda x: abs((x+np.pi) % (2*np.pi)-np.pi)
    pair_sums = [a+b for a, b in itertools.combinations_with_replacement(angles, 2)]
    return dict(roots=records, root_count=len(records), polynomial_radii=abs(zs).tolist(),
        delta2=min((wrap(a-b) for a, b in itertools.combinations(angles, 2)), default=None),
        delta4=min((wrap(a-b) for a, b in itertools.combinations(pair_sums, 2)), default=None),
        min_abs_slope_per_lambda_squared=min((abs(r['slope_per_lambda_squared']) for r in records), default=None))


def report(point, params):
    t0 = time.monotonic()
    p, K2, bits, meta = coefficient(params)
    fock = fock_decompose(K2, bits)
    n = p['n']; h = fock['quadratic']
    T = h[:n, n:]
    M = mp.matrix([[h[i, j]+h[n+i, n+j]+(p['chi']*meta['gamma'][i] if i == j else 0)
                    for j in range(n)] for i in range(n)])
    normal = {name: float(la.norm(dense(fock[name]), 2))
              for name in ('quadratic_lift', 'quartic', 'quartic_lift', 'higher', 'nonquadratic')}
    norm_pair = float(la.norm(dense(K2-fock['scalar']*mp.eye(len(bits))), 2))
    out = dict(point=point, dps=mp.mp.dps, scope='exact in g, second order in lambda; full physical two-cell Fock code',
        parameters={k: int(v) if k == 'n' else mp.nstr(v, mp.mp.dps) for k, v in p.items()},
        phase_convention='phiA=pi/(2*n), phiB=0, psiA=pi, psiB=pi/2; ports exp(-i*pi/4),exp(+i*pi/4)',
        physical_dimension=9, metadata={k: [mp.nstr(x, mp.mp.dps) for x in v] if isinstance(v, list) else mp.nstr(v, mp.mp.dps) for k, v in meta.items()},
        matrix_K2=matrix_record(K2), scalar=mp.nstr(mp.re(fock['scalar']), mp.mp.dps),
        quadratic=matrix_record(h), quartic=matrix_record(fock['quartic']),
        higher=matrix_record(fock['higher']), pair_indices=fock['pair_indices'],
        nontrivial_pair_norm=norm_pair, normal_ordered_norms=normal,
        bulk_hopping=matrix_record(T), bulk_onsite_including_field=matrix_record(M),
        quadratic_symbol=symbol(dense(T), dense(M)),
        runtime_seconds=time.monotonic()-t0)
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--point', choices=POINTS, default='resolvable')
    parser.add_argument('--dps', type=int, default=60)
    parser.add_argument('--g', help='override conversion; scale chi as g squared to preserve chosen leading symbol')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    mp.mp.dps = args.dps
    p = dict(POINTS[args.point])
    if args.g is not None:
        if 'chi' in p:
            p['chi'] = mp.nstr(mp.mpf(p['chi'])*(mp.mpf(args.g)/mp.mpf(p['g']))**2, args.dps)
        p['g'] = args.g
    out = report(args.point, p)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ('point', 'dps', 'normal_ordered_norms', 'quadratic_symbol', 'runtime_seconds')}, indent=2), flush=True)


if __name__ == '__main__':
    main()
