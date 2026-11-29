"""Track orthonormal band level equations in mass; retain literal complex tilts.

For n=5, the fifth-node mismatch is measured after enforcing equality
at the first four nodes. A sign change is a continuation lead, not proof
unless fixed-branch identity and reliability are verified. A second
target uses the n=4 nodes directly to seek at least four pairs at n=5.
"""
import argparse
import json
from pathlib import Path
import time

import numpy as np

from physical_search import Symbol, calibration, crossings, evaluate_candidate, physical_solve


def imaginary_directions(model, shape, grid, band):
    real = np.einsum('a,aij->ij',shape,model.generators[:3])
    _, vectors = np.linalg.eigh(model.dispersion(grid)+real)
    v = vectors[:,:,band]
    gradients = np.einsum('ki,aij,kj->ka',v.conj(),model.generators[3:],v).real
    _, _, directions = np.linalg.svd(gradients,full_matrices=False)
    return [(direction,float(np.max(np.abs(gradients@direction)))) for direction in directions]


def describe(model, shape, candidate, grid, curve):
    if not candidate['resolved_grid_cut']:
        return dict(number=None,unresolved=True,observed_grid_count=candidate['number'],
                    width=candidate['width'],physical_controls=candidate['physical_controls'])
    roots, chord = crossings(model,shape,candidate['level'],grid,curve)
    if len(roots) != candidate['number']:
        return dict(level_degeneracy=True,number=len(roots))
    p=candidate['physical_controls']
    quadratures = [p['mu']+p['eta'],p['mu'],p['re_L'],p['im_L'],p['re_R'],p['im_R']]
    magnitude = [quadratures[0],quadratures[1],abs(complex(p['re_L'],p['im_L'])),
                 abs(complex(p['re_R'],p['im_R']))]
    def ratio(x):
        absolute=[abs(v) for v in x if v]
        return float(max(absolute)/min(absolute))
    return dict(candidate,roots=roots,pair_chord=chord,
                min_abs_slope=min((abs(root['slope']) for root in roots),default=0),
                real_quadrature_ratio=ratio(quadratures),matrix_unit_ratio=ratio(magnitude))


def track(args):
    started=time.monotonic()
    checked, n3_shape=calibration(args.calibration)
    n4=json.loads(Path(args.n4_seed).read_text())['weak_controls_exact']
    n4_shape=np.array([float(n4[x]) for x in ('eta','kappaL_real','kappaR_real')])/Symbol(4,2).scale
    grid = (np.arange(args.grid)+.231)*2*np.pi/args.grid-np.pi
    result=dict(settings=vars(args),calibration=checked,paths=[])
    for n, target, start, mass_path in paths(args,n4_shape,n3_shape):
        band=n-1
        shape=start.copy()
        nodes=(np.arange(target)+.5)*np.pi/target
        path=dict(n=n,nodes=nodes.tolist(),band=band,points=[])
        result['paths'].append(path)
        for mass in mass_path:
            model=Symbol(n,mass)
            shape,nfev,scaled_error=physical_solve(model,nodes[:4],np.full(4,band),shape,args.budget)
            levels=model.eigenvalues(nodes,shape)[:,band]
            central,curve=evaluate_candidate(model,shape,grid)
            point=dict(mass=mass,carrier_gap=float(mass-2*np.cos(np.pi/(n+2))),
                       hopping_norm=float(model.scale),nfev=nfev,scaled_error=scaled_error,
                       n4_node_spread=float(np.ptp(levels[:4])*model.scale),
                       fit_level=float(np.mean(levels[:4])),
                       fifth_node_mismatch=(float((levels[4]-np.mean(levels[:4]))*model.scale)
                                              if len(levels)>4 else None),
                       reciprocal=describe(model,shape,central,grid,curve),chiral=None)
            # Below this precision floor, double-precision eigenvalue ripples
            # make horizontal level sweeps unsuitable as evidence. Preserve the
            # continuation shape/level for independent high-precision analysis.
            noise=central['double_precision_width_floor']
            point['double_precision_width_floor']=float(noise)
            path['points'].append(point)
            if central['number']>=6 and central['resolved_grid_cut']:
                directions=imaginary_directions(model,shape,grid,band)
                for direction,strength in directions:
                    for fraction in (.2,.5,1.):
                        step=min(.03,fraction*central['width']/model.scale/max(strength,1e-15))
                        chiral=np.r_[shape,step*direction]
                        candidate,ccurve=evaluate_candidate(model,chiral,grid)
                        if candidate['number'] < central['number'] or not candidate['resolved_grid_cut']:
                            continue
                        desc=describe(model,chiral,candidate,grid,ccurve)
                        if desc.get('level_degeneracy') or desc['pair_chord'] < 1e-5:
                            continue
                        score=(desc['number'],desc['min_abs_slope'],desc['pair_chord'])
                        old=point['chiral']
                        if old is None or score>(old['number'],old['min_abs_slope'],old['pair_chord']):
                            point['chiral']=desc
            result['elapsed_seconds']=time.monotonic()-started
            Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
            best=point['chiral'] or point['reciprocal']
            print(f"n={n} nodes={target} m={mass:.6g} crossings={best['number']} "
                  f"vmin={best.get('min_abs_slope',float('nan')):.3g} "
                  f"pair_chord={best.get('pair_chord',0):.3g} "
                  f"fifth={point['fifth_node_mismatch']}",flush=True)


def paths(args,n4_shape,n3_shape):
    for n in args.n:
        if n==4:
            for ms in (args.mass4_down,args.mass4_up):
                yield n,4,n4_shape,ms
        if n==5:
            for nodes in args.n5_nodes:
                for ms in (args.mass5_down,args.mass5_up):
                    yield n,nodes,n4_shape,ms
                if args.second_branch:
                    yield n,nodes,n3_shape[:3],args.mass5_down


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--n',nargs='+',type=int,choices=(4,5),default=[4,5])
    p.add_argument('--mass4-down',type=float,nargs='+',default=[2,1.98,1.95,1.925,1.9,1.875,1.85,1.825,1.8,1.78,1.76,1.75,1.74])
    p.add_argument('--mass4-up',type=float,nargs='+',default=[2,2.03,2.08,2.16,2.25])
    p.add_argument('--mass5-down',type=float,nargs='+',default=[2,1.99,1.97,1.95,1.93,1.91,1.89,1.875,1.86,1.845,1.83,1.815])
    p.add_argument('--mass5-up',type=float,nargs='+',default=[2,2.02,2.05,2.1,2.2,2.35,2.55,3,3.5])
    p.add_argument('--n5-nodes',type=int,nargs='+',default=[4,5],choices=(4,5))
    p.add_argument('--second-branch',action='store_true')
    p.add_argument('--grid',type=int,default=193)
    p.add_argument('--budget',type=int,default=150)
    p.add_argument('--calibration',default='contrib/unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json')
    p.add_argument('--n4-seed',default='contrib/d7_larger_n_20261129/continuation/n4_chiral.json')
    p.add_argument('--output',required=True)
    track(p.parse_args())
