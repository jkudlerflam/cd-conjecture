"""Physical Fermi data for the modified d=9 two-flavour diagnostic.

This is a bounded single-particle calculation, not a many-cell calculation
or an interval certificate. All derivatives use Euclidean-normalized
eigenvectors of the actual Bloch matrix. No whitening congruence is used.
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'

from pathlib import Path
from itertools import combinations_with_replacement
import hashlib
import importlib.util
import json
import time
import numpy as np
import scipy.linalg as la
from scipy.optimize import root_scalar

HERE = Path(__file__).resolve().parent
CONTRIB = HERE.parents[1]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


response = load('matching_response', CONTRIB/'markerless_all_n_20261118/response.py')
model = load('matching_model', CONTRIB/'markerless_all_n_20261118/model.py')
bounds = load('matching_bounds', CONTRIB/'markerless_uniform_matching_20261118/bounds.py')


def matrix_record(A):
    return {'real': np.asarray(A).real.tolist(),
            'imaginary': np.asarray(A).imag.tolist()}


def from_record(A):
    return np.asarray(A['real'])+1j*np.asarray(A['imaginary'])


def angular_distance(a, b):
    return abs(float(np.angle(np.exp(1j*(a-b)))))


def physical_fermi_data(T, M, F):
    """Polynomial root finding, then independent determinant refinement.

    Scaling the whole polynomial by one scalar improves balancing but
    changes neither eigenvectors nor eigenvalue derivatives.
    """
    n = len(T)
    I, Z = np.eye(n), np.zeros_like(T)
    scalar = max(la.norm(T, 2), la.norm(M+F, 2))
    roots = la.eigvals(np.block([[-(M+F)/scalar, -T.conj().T/scalar], [I, Z]]),
                       np.block([[T/scalar, Z], [Z, I]]))
    radial_error = float(max(abs(abs(roots)-1)))
    if radial_error > 1e-7:
        raise ValueError(f'Not all {2*n} roots lie on the unit circle: {radial_error}')

    def symbol(k):
        return T*np.exp(1j*k)+T.conj().T*np.exp(-1j*k)+M+F

    def derivative(k):
        return 1j*T*np.exp(1j*k)-1j*T.conj().T*np.exp(-1j*k)

    rows = []
    for k0 in sorted(np.angle(roots)):
        determinant = lambda k: float(la.det(symbol(k)/scalar).real)
        result = root_scalar(determinant, x0=k0, x1=k0+1e-6,
                             method='secant', xtol=1e-14, rtol=1e-14)
        assert result.converged
        k = result.root
        energies, vectors = la.eigh(symbol(k))
        branch = int(np.argmin(abs(energies)))
        u = vectors[:, branch]
        # A deterministic phase convention, without changing normalization.
        pivot = int(np.argmax(abs(u)))
        u = u*np.exp(-1j*np.angle(u[pivot]))
        slope = float(np.vdot(u, derivative(k)@u).real)
        step = 1e-5
        numerical_slope = float((la.eigvalsh(symbol(k+step))[branch]
                                -la.eigvalsh(symbol(k-step))[branch])/(2*step))
        rows.append({'k': float(k), 'band_index': branch, 'slope': slope,
                     'eigenvector': matrix_record(u),
                     'root_energy_residual': float(abs(energies[branch])),
                     'null_vector_residual': float(la.norm(symbol(k)@u)),
                     'other_band_gap': float(min(abs(np.delete(energies, branch)))),
                     'finite_difference_slope': numerical_slope,
                     'finite_difference_slope_relative_error': abs(numerical_slope/slope-1)})
    ks = [row['k'] for row in rows]
    pairs = list(combinations_with_replacement(range(2*n), 2))
    pair_rows = sorted((angular_distance(ks[i]+ks[j], ks[k]+ks[l]), (i,j), (k,l))
                       for a, (i,j) in enumerate(pairs) for (k,l) in pairs[:a])
    speeds = np.array([abs(row['slope']) for row in rows])
    return {'roots': rows, 'max_polynomial_root_radial_error': radial_error,
            'delta2': min(angular_distance(ks[i],ks[j]) for i in range(2*n) for j in range(i)),
            'delta4': pair_rows[0][0], 'closest_pair_sums': pair_rows[:5],
            'vhat_min': float(min(speeds)), 'vhat_max': float(max(speeds)),
            'velocity_ratio': float(max(speeds)/min(speeds))}


def diagnostic():
    n, q, w, D, eta, epsilon = 2, .21, .4, 8., .001, 1e-8
    td = eta/D**n
    ev, v, gamma = model.clock(n,q)
    zeta = float((v[0]*v[-1])**2)
    s0 = zeta*D**(-2*n-2)
    T, M = response.coefficients(n,D,w,3-ev,td)
    T = T*D**(2*n+2)
    M = (M+M.conj().T)/2*D**(2*n+2)
    F = epsilon*np.diag(gamma/q**2)
    data = physical_fermi_data(T,M,F)
    data.update({'status':'numerical free leading-band diagnostic; no interval or CFT certificate',
                 'n':n,'q':q,'w':w,'D':D,'eta':eta,'td':td,'epsilon':epsilon,
                 'Delta':3.,'phiA':float(np.pi/(2*n)),'phiB':0.,
                 'psiA':float(np.pi),'psiB':float(np.pi/2),
                 'clock_energy':float(ev),'clock_vector':v.tolist(),
                 'readout_profile':gamma.tolist(),'zeta':zeta,'s0':s0,
                 'T_normalized':matrix_record(T),'M_normalized':matrix_record(M),
                 'F_normalized':matrix_record(F),
                 'normalization':'h_eff = W hhat, W=lambda^2 g^2 s0; cell momentum; Euclidean physical flavour metric'})
    selector = (1-q*q)**2*q**(2*n+4)/(10*np.sqrt(2))
    data['selector_lambda_sufficient_upper_bound'] = float(selector)
    data['chi_over_g_squared'] = s0*epsilon/q**2
    data['physical_site_velocity_over_lambda_squared_g_squared'] = (n+1)*s0*data['vhat_min']
    return data


def main():
    start = time.monotonic()
    data = diagnostic()
    data['source_sha256'] = {str(path.relative_to(CONTRIB.parent)):hashlib.sha256(path.read_bytes()).hexdigest()
                             for path in (Path(__file__),
                                          CONTRIB/'markerless_all_n_20261118/response.py',
                                          CONTRIB/'markerless_all_n_20261118/model.py')}
    data['runtime_seconds'] = time.monotonic()-start
    (HERE/'diagnostic.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps({key:data[key] for key in ('n','D','td','epsilon','delta2','delta4',
                                               'vhat_min','vhat_max','velocity_ratio',
                                               'selector_lambda_sufficient_upper_bound',
                                               'runtime_seconds')},indent=2))


if __name__=='__main__':
    main()
