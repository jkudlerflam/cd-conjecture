"""Compare quartic and full-Fock Wick reorganizations in Gaussian frames.

The half-density frame and the actual leading free-sea covariance are
diagnostics. They do not solve the interacting self-energy. Both the
quartic-only and complete K2 reorganizations are saved. Port-fourth-order
terms remain outside every version of this calculation.
"""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import scipy.linalg as la
from scipy.integrate import quad_vec

import leading_symbols
from project_quartic import array, record
from fock_wick import all_coefficients, reorder, elementary_check, polynomial_shift_check


def symbol(T, M):
    n = len(T); scale = max(la.norm(T, 2), la.norm(M, 2))
    zs = la.eigvals(np.block([[-M/scale, -T.conj().T/scale], [np.eye(n), np.zeros((n, n))]]),
                   la.block_diag(T/scale, np.eye(n)))
    roots = []
    for z in sorted(zs, key=np.angle):
        if abs(abs(z)-1) > 1e-7:
            continue
        k = float(np.angle(z)); H = T*np.exp(1j*k)+T.conj().T*np.exp(-1j*k)+M
        e, U = la.eigh(H/scale); u = U[:, np.argmin(abs(e))]
        v = np.vdot(u, (1j*T*np.exp(1j*k)-1j*T.conj().T*np.exp(-1j*k))@u).real
        roots.append(dict(k=k, slope_per_lambda_squared=float(v), null_residual=float(la.norm(H@u))))
    wrap = lambda x: abs((x+np.pi) % (2*np.pi)-np.pi)
    sums = [a['k']+b['k'] for a, b in itertools.combinations_with_replacement(roots, 2)]
    return dict(root_count=len(roots), roots=roots, polynomial_radii=abs(zs).tolist(),
        delta4=min((wrap(a-b) for a, b in itertools.combinations(sums, 2)), default=None))


def contraction(U, pairs, rho):
    n = len(rho); idx = {tuple(pair): j for j, pair in enumerate(pairs)}

    def extended(i, j, k, l):
        if i == j or k == l:
            return 0
        sign = (1 if i < j else -1)*(1 if k < l else -1)
        return sign*U[idx[tuple(sorted((i, j)))], idx[tuple(sorted((k, l)))]]

    return np.array([[sum(extended(i, j, k, l)*rho[l, j]
                          for j in range(n) for l in range(n))
                      for k in range(n)] for i in range(n)])


def free_covariance(T, M, roots, tolerance):
    n = len(T); scale = max(la.norm(T, 2), la.norm(M, 2))

    def integrand(k):
        e, U = la.eigh((T*np.exp(1j*k)+T.conj().T*np.exp(-1j*k)+M)/scale)
        negative = U[:, e < 0]
        P = negative@negative.conj().T
        return np.r_[P.ravel(), (np.exp(-1j*k)*P).ravel()]/(2*np.pi)

    integral, error, info = quad_vec(integrand, -np.pi, np.pi, epsabs=tolerance,
        epsrel=tolerance, points=[r['k'] for r in roots], full_output=True)
    onsite = integral[:n*n].reshape(n, n)
    across = integral[n*n:].reshape(n, n)
    return np.block([[onsite, across], [across.conj().T, onsite]]), float(error), int(info.neval)


def calculate(data):
    point = data['point']; p = leading_symbols.POINTS[point].copy()
    p['g'] = float(data['parameters']['g']); p['chi'] = float(data['parameters']['chi'])
    n = p['n']; ev, v, gamma = leading_symbols.model.clock(n, p['q'])
    zeta = (v[0]*v[n])**2
    T0, M0 = leading_symbols.response.coefficients(n, p['D'], p['w'], p['Delta']-ev, p['td'])
    T0 *= p['g']**2*zeta; M0 *= p['g']**2*zeta
    field = p['chi']*np.diag(gamma); M0 += field
    reference = symbol(T0, M0)
    rho_coarse, error_coarse, neval_coarse = free_covariance(T0, M0, reference['roots'], 1e-10)
    rho, error, neval = free_covariance(T0, M0, reference['roots'], 1e-13)
    difference = float(la.norm(rho-rho_coarse, 2))
    assert difference < 1e-9
    h = array(data['quadratic']); U = array(data['quartic'])
    coefficients, higher_rebuild_error = all_coefficients(h, U, array(data['higher']))
    elementary_check()
    wick_polynomial_error = polynomial_shift_check()
    frames = {}
    for name, density in [('half_density', .5*np.eye(2*n)), ('leading_free_sea', rho)]:
        shift = contraction(U, data['pair_indices'], density)
        dressed = h+shift
        T = dressed[:n, n:]
        M = dressed[:n, :n]+dressed[n:, n:]+field
        frames[name] = dict(covariance=record(density), quadratic_contraction=record(shift),
            contraction_hermiticity_residual=float(la.norm(shift-shift.conj().T)),
            bulk_hopping=record(T), bulk_onsite=record(M), symbol=symbol(T, M))
        complete_h = reorder(coefficients, density, 1)
        complete_quartic = reorder(coefficients, density, 2)
        complete_T = complete_h[:n, n:]
        complete_M = complete_h[:n, :n]+complete_h[n:, n:]+field
        frames[name]['full_Fock_Wick'] = dict(
            scope='All degrees of exact-in-g K2 retained in this reference Gaussian frame; lambda^4 and interacting self-consistency remain omitted.',
            bulk_hopping=record(complete_T), bulk_onsite=record(complete_M),
            quartic=record(complete_quartic), symbol=symbol(complete_T, complete_M),
            correction_to_quartic_only_quadratic_norm=float(la.norm(complete_h-dressed, 2)),
            correction_to_empty_vacuum_quartic_norm=float(la.norm(complete_quartic-U, 2)))
    return dict(point=point,
        scope='Reference Gaussian Wick reorganizations, not an interacting self-energy solution or CFT theorem. Main frame symbols retain the quartic term; nested full_Fock_Wick symbols also retain every higher K2 Fock degree. Lambda^4 contributions remain omitted.',
        convention='rho_lj=<c_j^dagger c_l>, Delta h_ik=sum_jl Uextended_ij,kl rho_lj; offsite rho_01=integral exp(-ik) P_occupied(k) dk/(2pi).',
        reference_hopping=record(T0), reference_onsite=record(M0),
        reference_symbol=reference, empty_vacuum_symbol=data['quadratic_symbol'], frames=frames,
        covariance_quadrature=dict(coarse_tolerance=1e-10, fine_tolerance=1e-13,
            coarse_error_estimate=error_coarse, fine_error_estimate=error,
            norm_of_precision_difference=difference, coarse_evaluations=neval_coarse,
            fine_evaluations=neval),
        higher_Fock_reconstruction_error=higher_rebuild_error,
        elementary_triple_density_Wick_check=True,
        Gaussian_expectation_polynomial_shift_error=wick_polynomial_error,
        retained_higher_Fock_operator_norm=data['normal_ordered_norms']['higher'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(args.input.read_text()); output = calculate(data)
    args.output.write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps(dict(point=output['point'], frames={name: frame['symbol'] for name, frame in output['frames'].items()}, quadrature=output['covariance_quadrature']), indent=2))
