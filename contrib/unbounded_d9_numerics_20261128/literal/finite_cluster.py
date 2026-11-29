"""Finite-coupling spectra in an exact modified-d9 frozen open-cell sector.

The physical basis keeps all five head species, all clock positions and all
payloads; only exactly conserved even charged-head parity and total charge
are used. This is not a projected finite-order microscopic Hamiltonian.
The vacuum-clock code is used solely to identify and compare its low band.
"""
from __future__ import annotations
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import time
from itertools import product
from collections import defaultdict
import numpy as np
import scipy
import scipy.linalg as la
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, splu

ROOT = Path(__file__).resolve().parents[3]
SPEC = importlib.util.spec_from_file_location(
    'matching_cluster', ROOT/'contrib/markerless_uniform_matching_20261118/cluster.py')
cluster = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(cluster)
model = cluster.model


def record(A):
    A = np.asarray(A)
    return dict(real=A.real.tolist(), imaginary=A.imag.tolist())


def json_scalar(value):
    """Serialize NumPy scalar metadata without hiding unsupported objects."""
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f'Unsupported JSON object: {type(value).__name__}')


def opnorm(A):
    return float(la.norm(np.asarray(A), 2))


def point(n):
    return dict(q=.21, w=.4, D=2., Delta=3., g=.13, td=.08,
                phiA=np.pi/(2*n), phiB=0., psiA=np.pi, psiB=np.pi/2)


def literal_periodic(n, cells, params, states=None, active_ports=None):
    """Apply the same 81x81 physical bond to every cyclic pair, including wrap.

    Each boundary position is fixed exactly by conserved microscopic bond
    projectors. This is a physical invariant sector, not a periodicization
    of an effective Hamiltonian. At M=2 both oriented ports are included.
    """
    assert cells >= 2
    if states is None:
        states = []
        for parts in product(model.cell_words(n), repeat=cells):
            heads = tuple(s[1] for s in parts)
            if sum(h != 'W' for h in heads) % 2:
                continue
            states.append((sum((s[0] for s in parts), ()), heads,
                           tuple(s[2] for s in parts), sum((s[3] for s in parts), ())))
    index = {s[0]: i for i, s in enumerate(states)}
    bond, onsite, _ = model.bond(params)
    transitions = defaultdict(list)
    for row, col in zip(*np.nonzero(bond)):
        transitions[int(col)].append((int(row), bond[row, col]))
    rows, cols, values = [], [], []
    port_source = (model.IDX['W'], model.IDX['W'])
    port_targets = {(model.IDX['XA'], model.IDX['B']), (model.IDX['XB'], model.IDX['A'])}
    for col, state in enumerate(states):
        word = state[0]
        rows.append(col); cols.append(col); values.append(sum(onsite[x] for x in word))
        for site in range(len(word)):
            right = (site+1) % len(word)
            before = (word[site], word[right])
            for pair, value in transitions[9*before[0]+before[1]]:
                after = (pair//9, pair % 9)
                is_port = ((before == port_source and after in port_targets)
                           or (after == port_source and before in port_targets))
                if is_port and active_ports is not None and site//(n+1) not in active_ports:
                    continue
                target = list(word); target[site], target[right] = after
                target = tuple(target)
                assert target in index, ('literal sector leakage', word, site, target)
                rows.append(index[target]); cols.append(col); values.append(value)
    H = sp.csc_matrix((values, (rows, cols)), shape=(len(states),)*2)
    return states, H


def coefficients(H0, V, F, P, chi):
    """Complete full-Fock canonical K2/K4 on this literal sector.

    No Gaussian restriction and no deletion of cross-port sources is made.
    H0 includes finite g; lambda is the expansion parameter and hL=lambda²chi.
    """
    projector = (P@P.conj().T).tocsc()
    lu = splu(H0+projector)

    def R(A):
        A = A.toarray() if sp.issparse(A) else A
        return lu.solve(A)-P@(P.conj().T@A)

    VP = (V@P).toarray()
    X = R(VP)
    B, A = VP.conj().T@X, X.conj().T@X
    Y = V@X
    port4 = -Y.conj().T@R(Y)+(A@B+B@A)/2
    FP = (F@P).toarray()
    Z = R(FP)
    FPP = P.conj().T@FP
    mixed = X.conj().T@(F@X)+Z.conj().T@(V@X)+X.conj().T@(V@Z)-(A@FPP+FPP@A)/2
    field2 = -FP.conj().T@Z
    return dict(K2=-B+chi*FPP, port4=port4, mixed=mixed, field2=field2,
                K4=port4+chi*mixed+chi**2*field2)


def code(n, cells, states, params):
    ev, v, gamma = model.clock(n, params['q'])
    bits = list(product((0, 1), repeat=n*cells))
    bit_index = {b: i for i, b in enumerate(bits)}
    rows, cols, data = [], [], []
    for i, state in enumerate(states):
        if all(h == 'W' for h in state[1]):
            rows.append(i); cols.append(bit_index[state[3]])
            data.append(np.prod([v[j] for j in state[2]]))
    P = sp.csc_matrix((data, (rows, cols)), shape=(len(states), len(bits)))
    return ev, v, gamma, bits, P


def spectrum_by_charge(H, P, states, bits, tol=2e-13, dense_max=1600):
    """All low Fock states plus one auxiliary eigenvalue in each charge sector."""
    charges = np.array([sum(model.CHARGE[x] for x in s[0]) for s in states])
    code_charges = 2*np.array([sum(b) for b in bits])
    coo = H.tocoo()
    charge_leak = float(np.max(np.abs(coo.data)*(charges[coo.row] != charges[coo.col]), initial=0.))
    assert charge_leak == 0.
    N = P.shape[1]
    effective = np.zeros((N, N), complex)
    all_energies, rows = [], []
    for charge in sorted(set(code_charges)):
        t0 = time.monotonic()
        inds = np.flatnonzero(charges == charge)
        logical = np.flatnonzero(code_charges == charge)
        count = len(logical)
        block = H[inds][:, inds].tocsc()
        physical_code = P[inds][:, logical].toarray()
        if len(inds) <= dense_max:
            e, U = la.eigh(block.toarray(), subset_by_index=(0, count), driver='evr')
            method = 'dense Hermitian eigh evr'
        else:
            # Reproducible vector in the code plus a nonzero generic component.
            rng = np.random.default_rng(20261128+int(charge)+1009*len(bits[0]))
            start = physical_code@np.ones(count) + 1e-3*rng.normal(size=len(inds))
            e, U = eigsh(block, k=count+1, which='SA', tol=tol,
                         v0=start, ncv=min(len(inds), max(4*(count+1)+8, 40)), maxiter=10000)
            order = np.argsort(e); e, U = e[order], U[:, order]
            method = 'sparse Hermitian eigsh SA'
        # Complex ARPACK can return individually accurate but nonorthogonal
        # vectors inside a nearly degenerate Hermitian cluster.  Preserve the
        # entire returned subspace (including the extra auxiliary vector),
        # orthonormalize it, and diagonalize the literal H in that subspace.
        # Trimming before this step can corrupt the code polar-frame metric.
        raw_e = e.copy()
        raw_residuals = la.norm(block@U-U*e, axis=0)
        raw_gram = opnorm(U.conj().T@U-np.eye(U.shape[1]))
        Q, triangular = la.qr(U, mode='economic')
        basis_singular_values = la.svdvals(triangular)
        basis_min_singular = float(basis_singular_values[-1])
        basis_condition = float(basis_singular_values[0]/basis_singular_values[-1])
        assert basis_min_singular > .5 and basis_condition < 3., (charge, basis_min_singular, basis_condition)
        rayleigh = Q.conj().T@(block@Q)
        rayleigh_hermiticity = opnorm(rayleigh-rayleigh.conj().T)
        e, rotations = la.eigh((rayleigh+rayleigh.conj().T)/2)
        U = Q@rotations
        polished_gram = opnorm(U.conj().T@U-np.eye(U.shape[1]))
        polished_all_residuals = la.norm(block@U-U*e, axis=0)
        assert polished_gram < 1e-11, (charge, polished_gram)
        polish_shift = float(max(abs(e-raw_e)))
        auxiliary_gap = float(e[count]-e[count-1])
        e, U = e[:count], U[:, :count]
        residuals = la.norm(block@U-U*e, axis=0)
        A = physical_code.conj().T@U
        metric, S = la.eigh(A@A.conj().T)
        assert metric[0] > .5, (charge, metric[0])
        polar = (S@np.diag(1/np.sqrt(metric))@S.conj().T)@A
        effective[np.ix_(logical, logical)] = polar@np.diag(e)@polar.conj().T
        all_energies.extend(map(float, e))
        rows.append(dict(charge=int(charge), logical_particles=int(charge)//2,
                         literal_states=len(inds), code_states=count,
                         energies=e.tolist(), eigensolver_residuals=residuals.tolist(),
                         max_residual=float(max(residuals)), auxiliary_gap=auxiliary_gap,
                         min_code_overlap=float(metric[0]),
                         orthonormality_error=opnorm(U.conj().T@U-np.eye(count)),
                         raw_all_eigenpair_residuals=raw_residuals.tolist(),
                         raw_all_orthonormality_error=raw_gram,
                         raw_basis_singular_values=basis_singular_values.tolist(),
                         raw_basis_min_singular_value=basis_min_singular,
                         raw_basis_condition_number=basis_condition,
                         polished_all_eigenpair_residuals=polished_all_residuals.tolist(),
                         polished_all_orthonormality_error=polished_gram,
                         rayleigh_ritz_hermiticity_error=rayleigh_hermiticity,
                         rayleigh_ritz_max_eigenvalue_shift=polish_shift,
                         polishing='QR of all requested count+1 vectors, Hermitian Rayleigh-Ritz, then trim',
                         polar_unitarity_error=opnorm(polar@polar.conj().T-np.eye(count)),
                         method=method, seconds=time.monotonic()-t0))
        print('charge', charge, 'dim', len(inds), 'low', count,
              'residual', max(residuals), 'seconds', rows[-1]['seconds'], flush=True)
    energies = np.sort(all_energies)
    omitted = []
    for charge in sorted(set(charges)-set(code_charges)):
        inds = np.flatnonzero(charges == charge)
        block = H[inds][:, inds].tocsc()
        if len(inds) <= dense_max:
            e, U = la.eigh(block.toarray(), subset_by_index=(0, 0), driver='evr')
        else:
            e, U = eigsh(block, k=1, which='SA', tol=tol,
                         v0=np.linspace(1., 2., len(inds)), maxiter=10000)
        omitted.append(dict(charge=int(charge), literal_states=len(inds),
                            minimum_energy=float(e[0]),
                            residual=float(la.norm(block@U-U*e)),
                            excess_above_highest_code_band_energy=float(e[0]-energies[-1])))
    assert all(r['excess_above_highest_code_band_energy'] > 0 for r in omitted)
    return effective, dict(charge_conservation_error=charge_leak, charge_blocks=rows,
                          no_code_charge_blocks=omitted,
                          energies=energies.tolist(), low_bandwidth=float(energies[-1]-energies[0]),
                          smallest_adjacent_gap=float(np.min(np.diff(energies))),
                          max_eigenpair_residual=max(r['max_residual'] for r in rows),
                          min_auxiliary_gap=min(r['auxiliary_gap'] for r in rows))


def fock_summary(H, modes):
    f = cluster.fock_extract(H, modes)
    identity = np.eye(len(H))
    nontrivial = H-f['scalar']*identity
    return dict(vacuum_scalar=record(np.array([f['scalar']])),
                nonscalar_norm=opnorm(nontrivial), one_body=record(f['quadratic']),
                one_body_eigenvalues=la.eigvalsh(f['quadratic']).tolist(),
                quartic=record(f['quartic']), quartic_operator_norm=opnorm(f['quartic_operator']),
                higher_body_norm=opnorm(f['higher']),
                pair_indices=f['pair_indices'])


def selector_record(n, params, lam, chi, periodic=False):
    q = params['q']
    En = model.clock(n, q)[0]+1+q*q
    gamma = model.clock(n+1, q)[0]+1+q*q
    lower = (1-q*q)**2*q**(2*n+4)
    nu = 1+q*q-(n+2)*En
    required = dict(q_le_quarter=q <= .25, w_le_half=params['w'] <= .5,
                    Delta_equal_3=params['Delta'] == 3, D_nonnegative=params['D'] >= 0,
                    abs_g_le_quarter=abs(params['g']) <= .25,
                    abs_td_le_quarter=abs(params['td']) <= .25, hL_nonnegative=chi >= 0)
    margin = gamma-5*np.sqrt(2)*abs(lam)
    return dict(nu_head_required=nu, E_n=En, gamma=gamma, gamma_lower_bound=lower,
                safe_lambda=lower/(10*np.sqrt(2)), actual_lambda=lam,
                gamma_minus_5sqrt2lambda=margin, hypotheses=required,
                sufficient_sector_selection_bound_satisfied=bool(all(required.values()) and margin > 0),
                qualification='nu_head adds the constant cells*nu_head in this fixed-head sector; '
                'selected-sector theorem applies to compatible periodic rings. '
                + ('This ring is compatible but all listed hypotheses must hold.' if periodic else
                   'The current padded-open calculation is not itself a periodic ground-sector test.'))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text())
    n, cells = int(cfg.get('n', 2)), int(cfg.get('cells', 2))
    assert 1 <= n <= 3 and 1 <= cells <= 3
    periodic = bool(cfg.get('periodic', False))
    literal = literal_periodic if periodic else cluster.literal
    p = point(n); p.update(cfg.get('params', {}))
    chi = float(cfg.get('chi', .2))
    lambdas = cfg.get('lambdas', [.12, .06, .03])
    started = time.monotonic()
    states, Hraw = literal(n, cells, dict(p, lam=0., hL=0.))
    ev, v, gamma, bits, P = code(n, cells, states, p)
    H0 = Hraw-cells*ev*sp.eye(len(states), format='csc')
    _, H1 = literal(n, cells, dict(p, lam=1., hL=0.), states)
    V = H1-Hraw
    F = sp.diags([sum(x == model.IDX['L1'] for x in s[0]) for s in states], format='csc')
    gram_error = opnorm((P.conj().T@P).toarray()-np.eye(len(bits)))
    code_error = float(la.norm((H0@P).toarray()))
    assert gram_error < 1e-12 and code_error < 1e-12
    coefficient = None
    if cells == 2:
        coefficient = coefficients(H0, V, F, P, chi)
    out = dict(scope='Exact invariant frozen cell sector of literal physical d=9 modified family; '
                     'all five head species and every payload retained. No central charge extraction.',
               n=n, cells=cells, physical_d=9, cell_sites=n+1,
               boundary='periodic' if periodic else 'padded open',
               physical_interior_sites=cells*(n+1), represented_sites=cells*(n+1)+(0 if periodic else 2),
               parameters=p, chi=chi, field_rule='hL=lambda^2*chi',
               literal_states=len(states), logical_fock_dimension=len(bits),
               physical_code_gram_error=gram_error, zero_port_code_residual=code_error,
               precision='IEEE complex128; every result includes a posteriori residuals',
               clock_energy=ev, clock_vector=v.tolist(), clock_readout_profile=gamma.tolist(),
               visibility=float((v[0]*v[-1])**2),
               fock_scope='Normal ordering in the displayed linear cell/bit ordering. '
               'On periodic rings the wrapping bond has the corresponding Jordan-Wigner parity twist; '
               'a higher-degree full-Fock boundary term is not automatically a bulk interaction.',
               numpy_version=np.__version__, scipy_version=scipy.__version__,
               inputs_sha256={str(args.config): hashlib.sha256(args.config.read_bytes()).hexdigest()},
               rows=[])
    if coefficient is not None:
        out['coefficients'] = {k: record(vv) for k, vv in coefficient.items()}
        out['K2_fock'] = fock_summary(coefficient['K2'], n*cells)
        out['K4_fock'] = fock_summary(coefficient['K4'], n*cells)
        if periodic:
            _, Hport0 = literal(n, cells, dict(p, lam=1., hL=0.), states, {0})
            _, Hport1 = literal(n, cells, dict(p, lam=1., hL=0.), states, {1})
            left = coefficients(H0, Hport0-Hraw, F, P, 0.)['K2']
            right = coefficients(H0, Hport1-Hraw, F, P, 0.)['K2']
            field = chi*(P.conj().T@F@P).toarray()
            cross = coefficient['K2']-left-right-field
            out['two_oriented_port_cross_K2'] = record(cross)
            out['two_oriented_port_cross_K2_norm'] = opnorm(cross)
            out['two_oriented_port_cross_K2_nonscalar_norm'] = opnorm(cross-cross[0, 0]*np.eye(len(cross)))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for lam in lambdas:
        t0 = time.monotonic()
        H = H0+lam*V+lam*lam*chi*F
        hermitian = float(np.max(np.abs((H-H.conj().T).data), initial=0.))
        assert hermitian < 1e-13
        effective, data = spectrum_by_charge(H, P, states, bits,
                                             tol=cfg.get('tol', 2e-13),
                                             dense_max=cfg.get('dense_max', 1600))
        data.update(lam=lam, hL=lam*lam*chi, hermiticity_error=hermitian,
                    selector=selector_record(n, p, lam, chi, periodic),
                    exact_polar_frame=record(effective), full_fock=fock_summary(effective, n*cells),
                    norm_bound=float(np.max(np.asarray(abs(H).sum(axis=1)).ravel())),
                    seconds=time.monotonic()-t0)
        one = np.array(data['full_fock']['one_body_eigenvalues'])
        residual=data['max_eigenpair_residual']
        data['one_body_spacing_over_residual']=float(np.min(np.diff(one))/max(residual,1e-300))
        if coefficient is not None:
            second = lam*lam*coefficient['K2']
            fourth = second+lam**4*coefficient['K4']
            for name, approx in [('second', second), ('fourth', fourth)]:
                error = effective-approx
                nonscalar = error-error[0, 0]*np.eye(len(error))
                data[name+'_order_error'] = opnorm(error)
                data[name+'_order_nonscalar_error'] = opnorm(nonscalar)
                data[name+'_order_eigenvalue_error'] = float(np.max(abs(la.eigvalsh(approx)-np.array(data['energies']))))
            data['fourth_error_over_lambda6'] = data['fourth_order_error']/lam**6
            data['fourth_nonscalar_error_over_lambda6'] = data['fourth_order_nonscalar_error']/lam**6
        out['rows'].append(data)
        out['runtime_seconds']=time.monotonic()-started
        args.output.write_text(json.dumps(out, indent=2, default=json_scalar)+'\n')
        print('lambda', lam, 'complete', 'seconds', data['seconds'], flush=True)
    print('complete', str(args.output), 'seconds', out['runtime_seconds'], flush=True)


if __name__ == '__main__':
    main()
