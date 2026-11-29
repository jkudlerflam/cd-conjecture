"""Continue Fermi points using orthonormal physical band energies and gradients.

Only the specified two fields and two complex swaps vary. Computational
variables are divided by ||T||_2, restored before reporting. This is a
floating candidate finder. Sign brackets and independent exact certificates
have separate evidentiary roles.
"""
from __future__ import annotations

import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import time

import numpy as np
from scipy.optimize import brentq, least_squares


def profiles(n):
    weights = 2 / (n+2) * np.sin(np.pi*np.arange(1, n+2)/(n+2))**2
    p = np.cumsum(weights[::-1])[::-1][1:]
    left = p[1:]
    right = np.cumsum(weights)[:n-1]
    return p, left, right


def scalar_hopping(n, mass):
    size = n+1
    gap = mass - 2*np.cos(np.pi/(n+2))
    if gap <= 0:
        raise ValueError(f'Nonpositive single-carrier gap {gap}')
    one = mass*np.eye(size)-np.diag(np.ones(n), 1)-np.diag(np.ones(n), -1)
    pair = np.kron(one, np.eye(size))+np.kron(np.eye(size), one)
    resolvent = np.linalg.inv(pair)
    source = n*size
    point = resolvent[:, source].reshape(size, size)
    left = np.zeros((n, size, size))
    right = np.zeros_like(left)
    for j in range(n):
        left[j, j, :] = point[j, :]
        right[j, :, j] = point[:, j]
    return -2*left.reshape(n, -1) @ resolvent @ right.reshape(n, -1).T


def control_matrices(n):
    p, left, right = profiles(n)
    upper_l = np.diag(left, 1)
    upper_r = np.diag(right, 1)
    return np.array([np.diag(p), upper_l+upper_l.T, upper_r+upper_r.T,
                     1j*(upper_l-upper_l.T), 1j*(upper_r-upper_r.T)])


class Symbol:
    def __init__(self, n, mass):
        self.n = n
        self.mass = mass
        physical = scalar_hopping(n, mass)
        self.scale = np.linalg.norm(physical, ord=2)
        self.T = physical/self.scale
        self.generators = control_matrices(n)

    def dispersion(self, k):
        phase = np.exp(1j*np.asarray(k))[..., None, None]
        return phase*self.T+phase.conj()*self.T.T

    def eigenvalues(self, k, shape):
        background = np.einsum('a,aij->ij', shape, self.generators[:len(shape)])
        return np.linalg.eigvalsh(self.dispersion(k)+background)

    def coefficients(self, level, shape):
        shape = np.pad(shape, (0, 5-len(shape)))
        normalized = [-level, shape[0], shape[1], shape[3], shape[2], shape[4]]
        return dict(zip(('mu','eta','re_L','im_L','re_R','im_R'),
                        map(float, self.scale*np.asarray(normalized))))


def maximize_grid_count(grid, values):
    """Optimal horizontal cut of all linearly interpolated ordered band branches.

    Every adjacent momentum segment contributes +1 between its two ordered
    eigenvalues. Its two endpoints cause opposite events in a level sweep.
    The resulting intervals contain levels with certified-by-sign lower
    counts once their endpoint eigenvalues are validated independently.
    """
    if len(grid) != len(values):
        raise ValueError('Every wave number requires one ordered spectrum')
    following = np.roll(values, -1, axis=0)
    lower = np.minimum(values, following).reshape(-1)
    upper = np.maximum(values, following).reshape(-1)
    nonconstant = lower < upper
    stops = np.r_[lower[nonconstant], upper[nonconstant]]
    signs = np.r_[np.ones(nonconstant.sum(), dtype=int), -np.ones(nonconstant.sum(), dtype=int)]
    unique, indices = np.unique(stops, return_inverse=True)
    counts = np.cumsum(np.bincount(indices, weights=signs).astype(int))[:-1]
    best = int(counts.max())
    # Merge neighbouring intervals of the same count before choosing the
    # widest plateau. Many non-extremal sample values leave the count fixed.
    above = np.r_[False, counts == best, False]
    changes = np.flatnonzero(above[:-1] != above[1:])
    options = [(float(unique[j]-unique[i]), float((unique[j]+unique[i])/2))
               for i, j in changes.reshape(-1, 2)]
    width, level = max(options)
    return best, level, width


def crossings(symbol, shape, level, grid, values):
    hits = []
    for i, k in enumerate(grid):
        j = (i+1) % len(grid)
        left, right = float(k), float(grid[j]) if j else float(grid[0]+2*np.pi)
        for band in np.flatnonzero((values[i]-level)*(values[j]-level) < 0):
            f = lambda angle: symbol.eigenvalues(angle, shape)[band]-level
            root = brentq(f, left, right, xtol=2e-14)
            phase = np.exp(1j*root)
            background = np.einsum('a,aij->ij', shape, symbol.generators[:len(shape)])
            energies, vectors = np.linalg.eigh(symbol.dispersion(root)+background)
            vec = vectors[:, band]
            derivative = 1j*(phase*symbol.T-phase.conjugate()*symbol.T.T)
            slope = float(np.vdot(vec, derivative @ vec).real*symbol.scale)
            hits.append({'k':root,'band':int(band),'slope':slope,
                         'eigenvalue_residual':float(abs(energies[band]-level)*symbol.scale)})
    products = [np.exp(1j*(a['k']+b['k'])) for a,b in combinations_with_replacement(hits,2)]
    margin = min((abs(a-b) for a,b in combinations(products,2)), default=0.0)
    if len(hits)>2 and not np.any(shape[3:]):
        margin = 0.0   # distinct reciprocal pairs both have unit product
    return hits, float(margin)


def physical_solve(symbol, angles, bands, seed, budget=100):
    """Match one horizontal level at selected momenta, eliminating the first field.

    The derivative of E_b(k) is the normalized Hellmann-Feynman expectation
    of each *physical* control generator. The cosine transform of the real
    target nodes also separates symmetric differences at very different scales.
    """
    size = len(seed)
    h0 = symbol.dispersion(angles)
    gen = symbol.generators[:size]
    cosines = np.cos(np.arange(len(angles))[:,None] *
                     (np.arange(len(angles))[None,:]+.5)*np.pi/len(angles))[1:]
    # A left preconditioner only changes the least-squares metric: in the
    # square case it leaves the equations and their Newton steps unchanged.
    weights = np.asarray(6.0**np.arange(len(angles)-1))
    transform = weights[:,None]*cosines/len(angles)
    previous, cached = None, None

    def evaluate(x):
        nonlocal previous, cached
        if previous is None or not np.array_equal(x, previous):
            e, u = np.linalg.eigh(h0+np.einsum('a,aij->ij', x, gen))
            modes = u[np.arange(len(angles)), :, bands]
            gradients = np.einsum('ki,aij,kj->ka', modes.conj(), gen, modes).real
            en = e[np.arange(len(angles)), bands]
            previous = x.copy()
            # Gain prevents premature tolerance stops near narrow band features.
            gain = 1e4
            cached = (gain*(transform @ (en-en.mean())), gain*(transform @ gradients))
        return cached
    result = least_squares(lambda x: evaluate(x)[0], seed, jac=lambda x: evaluate(x)[1],
                           bounds=(-25,25), xtol=4e-15, ftol=4e-15, gtol=4e-15,
                           max_nfev=budget)
    return result.x, int(result.nfev), float(np.max(abs(result.fun)))


def evaluate_candidate(symbol, shape, grid):
    curve = symbol.eigenvalues(grid, shape)
    best, level, width = maximize_grid_count(grid, curve)
    # Include a literal (finite decimal in JSON) and normalized coordinates
    # for convenient reruns. Coefficients below are in units tau.
    width=float(width*symbol.scale)
    floor=100*np.finfo(float).eps*(1+abs(level))*symbol.scale
    return dict(number=best, level=level, width=width,
                resolved_grid_cut=bool(best<=2*symbol.n and best%2==0 and width>floor),
                double_precision_width_floor=float(floor),
                normalized_shape=list(map(float,shape)),
                physical_controls=symbol.coefficients(level,shape)), curve


def calibration(prior):
    ref = json.loads(Path(prior).read_text())
    from fractions import Fraction
    physical_t = np.array([[float(Fraction(v)) for v in row] for row in ref['T']])
    model = Symbol(3,2)
    ctrl = ref['physical_controls_decimal']
    shape = np.array([ctrl['eta'],ctrl['kappaL'][0],ctrl['kappaR'][0],
                      ctrl['kappaL'][1],ctrl['kappaR'][1]])/model.scale
    grid = np.arange(257)*2*np.pi/257-np.pi
    roots, gap = crossings(model,shape,-ctrl['mu']/model.scale,grid,model.eigenvalues(grid,shape))
    error = float(np.max(abs(np.array([r['k'] for r in roots])-ref['k_decimal'])))
    terror = float(np.max(abs(model.T*model.scale-physical_t)))
    assert error < 2e-9 and terror < 1e-13 and gap > .034
    return dict(n3_momentum_error=error,n3_hopping_error=terror,pair_chord=gap), shape


def save(output, result):
    if output:
        Path(output).write_text(json.dumps(result,indent=2)+'\n')


def search(args):
    started = time.perf_counter()
    check, prior_shape = calibration(args.calibration)
    rng = np.random.default_rng(args.seed)
    grid = (np.arange(args.grid)+.23)*2*np.pi/args.grid-np.pi
    result = dict(calibration=check,goal='orthonormal physical leading-band search',
                  configuration=vars(args),results=[])
    for mass in args.mass:
        model = Symbol(args.n,mass)
        best = None
        record = dict(n=args.n,mass=mass,carrier_gap=float(mass-2*np.cos(np.pi/(args.n+2))),
                      hopping_norm=float(model.scale),best=None,trial_counts={},solves=0,nfev=0)
        result['results'].append(record)

        def update(shape, context):
            nonlocal best
            candidate, values = evaluate_candidate(model,shape,grid)
            key = str(candidate['number']) if candidate['resolved_grid_cut'] else 'unresolved'
            record['trial_counts'][key] = record['trial_counts'].get(key, 0)+1
            if not candidate['resolved_grid_cut']:
                return candidate
            rank = (candidate['number'],candidate['width'])
            if best is None or rank > (best['number'],best['width']):
                candidate['roots'], candidate['pair_chord'] = crossings(model,shape,candidate['level'],grid,values)
                assert len(candidate['roots']) == candidate['number']
                best = dict(candidate,source=context)
                record['best'] = best
                result['elapsed_seconds'] = time.perf_counter()-started
                save(args.output,result)
            return candidate

        for trial in range(args.trials):
            branch = trial % args.n
            if trial == 0:
                branch = args.n-1
                shape = prior_shape[:3].copy()
            else:
                shape = rng.uniform(-1,1,3)*10**rng.uniform(-1,1)
            count = min(4,args.n)
            angles = (np.arange(count)+.5)*np.pi/count
            if trial % 3 == 2:
                angles += rng.uniform(-.15,.15,count)*np.pi/count
            if args.complex:
                count = 6
                angles = (np.arange(count)+.2)*2*np.pi/count-np.pi
                angles += rng.uniform(-.16,.16,count)*2*np.pi/count
                shape = np.r_[shape, rng.uniform(-.1,.1,2)]
            update(shape,dict(trial=trial,kind='initial',target_band=branch))
            shape, nfev, residual = physical_solve(model,angles,np.full(count,branch),shape,args.budget)
            record['solves'] += 1
            record['nfev'] += nfev
            fitted = update(shape,dict(trial=trial,kind='level fit',target_band=branch,
                                       target_k=angles.tolist(),scaled_residual=residual))
            # A tiny imaginary component splits reciprocal pairs, with its
            # amplitude tied to the measured level interval in this fit.
            if not args.complex and fitted['resolved_grid_cut'] and fitted['number'] >= 4:
                for multiplier in (1,10,100):
                    scale = max(4e-15,multiplier*fitted['width']/model.scale)
                    update(np.r_[shape,scale*np.array([.375,1.0])],
                           dict(trial=trial,kind='chiral tilt',tilt_normalized=scale,fit_residual=residual))
        result['elapsed_seconds'] = time.perf_counter()-started
        save(args.output,result)
        b=record['best']
        if b is None:
            print(f'n={args.n} mass={mass} no resolved horizontal cut',flush=True)
        else:
            print(f"n={args.n} mass={mass} roots={b['number']} width={b['width']:.6g} chord={b['pair_chord']:.6g} {b['physical_controls']}",flush=True)
    return result


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n',type=int,default=4)
    parser.add_argument('--mass',type=float,nargs='+',default=[2.])
    parser.add_argument('--trials',type=int,default=1)
    parser.add_argument('--budget',type=int,default=100)
    parser.add_argument('--grid',type=int,default=129)
    parser.add_argument('--seed',type=int,default=291129)
    parser.add_argument('--complex',action='store_true')
    parser.add_argument('--calibration',default='contrib/unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json')
    parser.add_argument('--output')
    search(parser.parse_args())
