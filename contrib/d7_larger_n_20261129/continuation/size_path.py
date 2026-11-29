"""Continue n=4 level equations to the physical n=5 generators and transport.

The interpolating matrices are numerical scaffolding. Only endpoints t=1
are seven-state n=5 candidates. The same four real controls are applied
at every intermediate step. An imaginary tilt is added only at the
physical endpoint and measured there.
"""
import argparse
import json
from pathlib import Path
import time

import numpy as np

from continue_mass import describe, imaginary_directions
from physical_search import Symbol, evaluate_candidate, physical_solve


def embed(data, slot):
    indices=[j for j in range(5) if j!=slot]
    out=np.zeros((*data.shape[:-2],5,5),dtype=data.dtype)
    out[...,np.ix_(indices,indices)[0],indices]=data
    return out


def endpoint(model,x,grid):
    shape=x[1:]
    central,curve=evaluate_candidate(model,shape,grid)
    real=describe(model,shape,central,grid,curve)
    noise=100*np.finfo(float).eps*(1+abs(central['level']))*model.scale
    output=dict(reciprocal=real,double_width_floor=noise,chiral=None)
    if central['number']>2*model.n or central['width']<=noise:
        return output
    for direction,strength in imaginary_directions(model,shape,grid,4):
        for fraction in (.2,.55,.95):
            step=min(.03,fraction*central['width']/model.scale/max(strength,1e-15))
            chiral=np.r_[shape,step*direction]
            candidate,curve=evaluate_candidate(model,chiral,grid)
            if candidate['number']<central['number'] or candidate['width']<noise:
                continue
            info=describe(model,chiral,candidate,grid,curve)
            if info.get('level_degeneracy') or info['pair_chord']<1e-5:
                continue
            old=output['chiral']
            if old is None or (info['number'],info['pair_chord'])>(old['number'],old['pair_chord']):
                output['chiral']=info
    return output


class MatrixPath:
    def __init__(self,model,slot,nodes,start_shape,spectator):
        self.nodes=nodes
        small=Symbol(4,2.)
        self.model=model
        shape,_,_=physical_solve(small,nodes,np.full(4,3),start_shape,180)
        en=small.eigenvalues(nodes,shape)[:,3]
        self.start=np.r_[-np.mean(en),shape]
        self.h0=embed(small.dispersion(nodes),slot)
        # This spectator has a specified negative *total* energy at t=0.
        self.h0[:,slot,slot]=-abs(spectator)-self.start[0]
        self.dh=model.dispersion(nodes)-self.h0
        self.g0=np.concatenate(([np.eye(5)],embed(small.generators[:3],slot)))
        self.dg=np.concatenate(([np.eye(5)],model.generators[:3]))-self.g0

    def data(self,t,x):
        gen=self.g0+t*self.dg
        h=self.h0+t*self.dh+np.einsum('a,aij->ij',x,gen)
        e,u=np.linalg.eigh(h)
        v=u[:,:,-1]
        j=np.einsum('ki,aij,kj->ka',v.conj(),gen,v).real
        return e[:,-1],j,v

    def tangent(self,t,x):
        _,jac,v=self.data(t,x)
        step=self.dh+np.einsum('a,aij->ij',x,self.dg)
        forcing=np.einsum('ki,kij,kj->k',v.conj(),step,v).real
        return np.linalg.lstsq(jac,-forcing,rcond=2e-16)[0]

    def correct(self,t,x):
        for i in range(16):
            f,jac,_=self.data(t,x)
            norm=np.max(np.abs(f))
            if norm<8*np.finfo(float).eps*(1+np.max(np.abs(x))):
                return x,i,norm
            dx=np.linalg.lstsq(jac,-f,rcond=2e-16)[0]
            for power in range(10):
                y=x+2.**(-power)*dx
                if np.max(np.abs(y))>300:
                    continue
                if np.max(abs(self.data(t,y)[0]))<norm:
                    x=y
                    break
            else:
                break
        return None,i,float(norm)


def follow(path,args):
    t=0.
    x=path.start
    step=args.max_step
    best_res=None
    steps=0
    for attempted in range(args.attempts):
        dt=min(1.-t,step)
        predicted=x+dt*path.tangent(t,x)
        end,iterations,residual=path.correct(t+dt,predicted)
        if end is None:
            best_res=residual
            step=dt/2
            if step<args.min_step:
                break
            continue
        t+=dt
        x=end
        steps+=1
        best_res=residual
        if t==1:
            break
        step=min(args.max_step,dt*(1.5 if iterations<=6 else 1.05))
    return dict(t=t,steps=steps,attempted=attempted+1,last_residual=best_res,
                final_normalized_controls=x.tolist())


def run(args):
    started=time.monotonic()
    n4=json.loads(Path(args.n4_seed).read_text())['weak_controls_exact']
    s=Symbol(4,2.)
    anchor=np.array([float(n4[x]) for x in ('eta','kappaL_real','kappaR_real')])/s.scale
    points=[]
    grid=(np.arange(args.grid)+.231)*2*np.pi/args.grid-np.pi
    for mass in args.mass:
        model=Symbol(5,mass)
        for count in args.target:
            nodes=((np.arange(count)+.5)*np.pi/count)[:4]
            for slot in args.slot:
                path=MatrixPath(model,slot,nodes,anchor,args.spectator)
                result=follow(path,args)
                result.update(mass=mass,slot=slot,target_nodes=nodes.tolist())
                if result['t']==1:
                    x=np.array(result['final_normalized_controls'])
                    result['endpoint']=endpoint(model,x,grid)
                    if count==5:
                        missed=model.eigenvalues(4.5*np.pi/5,x[1:])[-1]+x[0]
                        result['fifth_mismatch']=float(missed*model.scale)
                points.append(result)
                Path(args.output).write_text(json.dumps(dict(settings=vars(args),paths=points,
                    wall_seconds=time.monotonic()-started),indent=2)+'\n')
                print(f"mass={mass} nodes={count} slot={slot} t={result['t']:.5g} "
                      f"steps={result['steps']} endpoint_roots="
                      f"{result.get('endpoint',{}).get('reciprocal',{}).get('number')}",flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mass',type=float,nargs='+',default=[1.87,1.95,2.,2.15])
    p.add_argument('--target',type=int,nargs='+',default=[4,5],choices=[4,5])
    p.add_argument('--slot',type=int,nargs='+',default=[0,2,4],choices=range(5))
    p.add_argument('--grid',type=int,default=193)
    p.add_argument('--spectator',type=float,default=2.)
    p.add_argument('--max-step',type=float,default=.04)
    p.add_argument('--min-step',type=float,default=1e-5)
    p.add_argument('--attempts',type=int,default=220)
    p.add_argument('--n4-seed',default='contrib/d7_larger_n_20261129/continuation/n4_chiral.json')
    p.add_argument('--output',required=True)
    run(p.parse_args())
