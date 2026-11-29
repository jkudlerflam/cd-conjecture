"""Move four physical reciprocal roots independently and measure the fifth.

The fifth cosine follows from Vieta without dividing by a small velocity.
All control changes in reported distances are in units tau. The fixed-mass
trace certificate can exclude ten roots even when a near-coincident target
set is too poorly conditioned for a meaningful floating root interpolation.
"""
import argparse
import json
from pathlib import Path
import time

import numpy as np

from physical_search import Symbol


def levels(model, gen, x, cosine, band):
    phase=cosine+1j*np.sqrt(1-cosine*cosine)
    transport=phase[:,None,None]*model.T
    h=transport+transport.conj().transpose(0,2,1)+np.einsum('a,aij->ij',x,gen)
    e,u=np.linalg.eigh(h)
    v=u[np.arange(4),:,band]
    dk=1j*(transport-transport.conj().transpose(0,2,1))
    vcos=-np.einsum('ki,kij,kj->k',v.conj(),dk,v).real/phase.imag
    jac=np.einsum('ki,aij,kj->ka',v.conj(),gen,v).real
    return e[np.arange(4),band],jac,vcos


def targets(rng,count):
    base=np.cos((np.arange(4)+.5)*np.pi/4)
    fixed=[[.98,.94,.89,.8],[-.8,-.89,-.94,-.98],[.97,.82,-.81,-.96],
           [.7,.5,.3,.1],[-.1,-.3,-.5,-.7],[.6,.2,-.2,-.6],
           [.45,.21,-.01,-.18],[.99,.72,-.42,-.76],
           [.9,.1,.01,-.8],[.96,.87,.73,-.92]]
    for excluded in range(5):
        fixed.append(np.delete(np.cos((np.arange(5)+.5)*np.pi/5),excluded).tolist())
    out=[base]+[np.array(t) for t in fixed]
    while len(out)<count:
        c=np.sort(rng.uniform(-.985,.985,size=4))[::-1]
        if np.min(-np.diff(c))>.035:
            out.append(c)
    return out[:count]


def follow(model,gen,tr,seed,band,base,target,nsteps):
    x=seed.copy()
    variation=(target-base)/nsteps
    for j in range(nsteps+1):
        c=base+j*variation
        if j:
            x+=np.linalg.solve(jac,-slope*variation)
        for iteration in range(8):
            en,jac,slope=levels(model,gen,x,c,band)
            if np.max(abs(en)) < (1+np.linalg.norm(x,np.inf))*8*np.finfo(float).eps:
                break
            change=np.linalg.lstsq(jac,-en,rcond=2e-16)[0]
            if np.max(np.abs(change))>.25:
                return dict(reached=False,reason='large interpolation correction',step=j)
            x+=change
        if max(abs(en)) > (1+np.linalg.norm(x,np.inf))*1e-12:
            return dict(reached=False,reason='residual',step=j)
    forced=-tr@x/2-c.sum()
    dxdc=np.linalg.solve(jac,-np.diag(slope))
    gradient=-tr@dxdc/2-1
    physical=x*model.scale
    literal_distance=physical-seed*model.scale
    literal_distance[1]+=literal_distance[0]  # max over mu,mu+eta,L,R
    return dict(reached=True,physical_real_controls=physical.tolist(),
                maximum_literal_control_displacement=float(np.max(abs(literal_distance))),
                target_cosines=c.tolist(),max_eigenvalue_residual=float(np.max(abs(en))*model.scale),
                max_linearized_cosine_error=float(np.max(abs(en/slope))),
                fifth_cosine=float(forced),fifth_cosine_gradient=gradient.tolist(),
                min_singular_value=float(np.linalg.svd(jac,compute_uv=False)[-1]))


def run(args):
    started=time.monotonic()
    sets=targets(np.random.default_rng(args.seed),args.targets)
    anchors=json.loads(Path(args.anchors).read_text())['by_mass']
    output=dict(seed=args.seed,interpolation_steps=args.steps,target_count=len(sets),branches=[])
    for mass,rows in anchors.items():
        model=Symbol(5,float(mass))
        gen=np.concatenate(([np.eye(5)],model.generators[:3]))
        tr=np.array([np.trace(np.linalg.solve(model.T,g)).real for g in gen])
        for index,row in enumerate(rows):
            seed=np.array(row,dtype=float)/model.scale
            en=model.eigenvalues(np.arccos(sets[0]),seed[1:])+seed[0]
            band=np.argmin(abs(en),axis=1)
            results=[follow(model,gen,tr,seed,band,sets[0],qs,args.steps) for qs in sets]
            kept=[r for r in results if r['reached'] and r['max_linearized_cosine_error']<2e-4]
            if not kept:
                raise ValueError('No resolved base point')
            summary=dict(mass=mass,branch=index,ordered_bands=band.tolist(),
                         resolved=len(kept),total=len(results),
                         min_abs_fifth_cosine=min(abs(r['fifth_cosine']) for r in kept),
                         max_abs_fifth_cosine=max(abs(r['fifth_cosine']) for r in kept),
                         max_literal_control_displacement=max(r['maximum_literal_control_displacement'] for r in kept),
                         max_cosine_error=max(r['max_linearized_cosine_error'] for r in kept),
                         base=results[0],nearest=min(kept,key=lambda r:abs(r['fifth_cosine'])),
                         widest=max(kept,key=lambda r:r['maximum_literal_control_displacement']),
                         unresolved=[i for i,r in enumerate(results) if r not in kept])
            output['branches'].append(summary)
            output['elapsed_seconds']=time.monotonic()-started
            Path(args.output).write_text(json.dumps(output,indent=2)+'\n')
            print(mass,index,len(kept),'/',len(results),'range',summary['min_abs_fifth_cosine'],
                  summary['max_abs_fifth_cosine'],'dx',summary['max_literal_control_displacement'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--anchors',default=Path(__file__).with_name('anchors5.json'))
    p.add_argument('--targets',type=int,default=48)
    p.add_argument('--steps',type=int,default=12)
    p.add_argument('--seed',type=int,default=112955)
    p.add_argument('--output',required=True)
    run(p.parse_args())
