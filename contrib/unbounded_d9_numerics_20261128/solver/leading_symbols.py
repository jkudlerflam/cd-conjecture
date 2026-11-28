"""Tiny carrier diagnostics; all slopes are in the physical flavour metric."""
import itertools
import json
from pathlib import Path
import sys

import numpy as np
import scipy.linalg as la

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'markerless_all_n_20261118'))
import model
import response

POINTS = {
    'baseline': dict(n=2, q=.21, w=.4, D=2., Delta=3., g=.13, td=.08, chi=0.),
    'resolvable': dict(n=2, q=.5, w=.8, D=1., Delta=.5, g=.1, td=.01, chi=2.5e-9),
    'team_c': dict(n=2, q=.21, w=.4, D=8., Delta=3., g=.13, td=.001/64, epsilon=1e-8),
}


def calculate(p):
    n = p['n']; ev, v, gamma = model.clock(n, p['q']); zeta = (v[0]*v[-1])**2
    T, M = response.coefficients(n, p['D'], p['w'], p['Delta']-ev, p['td'])
    T *= p['g']**2*zeta; M *= p['g']**2*zeta
    chi = p.get('chi', p['g']**2*zeta*p['D']**(-2*n-2)*p.get('epsilon', 0)/p['q']**2)
    M += chi*np.diag(gamma)
    scale = max(la.norm(T, 2), la.norm(M, 2))
    zs = la.eigvals(np.block([[-M/scale, -T.T/scale], [np.eye(n), np.zeros((n, n))]]),
                   la.block_diag(T/scale, np.eye(n)))
    roots = []
    for z in sorted(zs, key=np.angle):
        if abs(abs(z)-1) > 1e-7:
            continue
        k = float(np.angle(z)); H = T*np.exp(1j*k)+T.T*np.exp(-1j*k)+M
        e, U = la.eigh(H/scale); u = U[:, np.argmin(abs(e))]
        speed = float(np.vdot(u, (1j*T*np.exp(1j*k)-1j*T.T*np.exp(-1j*k))@u).real)
        roots.append(dict(k=k, slope_per_lambda_squared=speed,
            null_residual=float(la.norm(H@u)),
            eigenvector={'real': u.real.tolist(), 'imaginary': u.imag.tolist()}))
    angles = [r['k'] for r in roots]
    sums = [a+b for a, b in itertools.combinations_with_replacement(angles, 2)]
    wrap = lambda x: abs((x+np.pi) % (2*np.pi)-np.pi)
    return dict(parameters=p, chi=chi, clock_energy=ev, zeta=zeta, gamma=gamma.tolist(),
        roots=roots, root_count=len(roots), polynomial_radii=abs(zs).tolist(),
        hopping_spectral_norm_per_lambda_squared=float(la.norm(T, 2)),
        min_abs_slope_per_lambda_squared=min((abs(r['slope_per_lambda_squared']) for r in roots), default=None),
        delta4=min((wrap(a-b) for a, b in itertools.combinations(sums, 2)), default=None),
        scope='leading lambda^2 g^2 physical quadratic symbol only; no finite-g or sector conclusion')


if __name__ == '__main__':
    output = {name: calculate(p) for name, p in POINTS.items()}
    (HERE/'leading_symbols.json').write_text(json.dumps(output, indent=2)+'\n')
    for name, record in output.items():
        print(name, record['root_count'], record['min_abs_slope_per_lambda_squared'], record['delta4'])
