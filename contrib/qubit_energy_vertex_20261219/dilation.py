"""Convex outer bounds using real scaling eigenvalues and two-point congruence."""
from pathlib import Path
import sys
from itertools import product

import numpy as np
from scipy.optimize import linprog
from mix import load, matrix
from scale import paired, trace_bounds


def supports(c,d,tol):
    """Independent upper support functions for the two rows of F."""
    assert all(np.min(w[:,0,1]*w[:,1,0])>=0 for w in (c,d))
    c=-(c+c.swapaxes(-2,-1))/2
    d=-(d+d.swapaxes(-2,-1))/2
    assert min(np.linalg.eigvalsh(c).ravel())>0 and min(np.linalg.eigvalsh(d).ravel())>0
    unit=np.array([(1,0),(0,1),(1,1),(1,-1),(1,2),(2,1),(1,-2),(2,-1),
                   (1,3),(3,1),(1,-3),(3,-1),(2,3),(3,2),(2,-3),(3,-2),
                   (3,4),(4,3),(3,-4),(4,-3),(1,4),(4,1),(1,5),(5,1)],float)
    bounds=np.full((len(unit),len(unit)),np.inf)
    count=0
    who=np.zeros_like(bounds,dtype=int)
    for idx,(x,y) in enumerate(zip(c,d)):
        a=np.diag([1,-1])
        matrices=[x-tol*abs(x), x-tol*a@abs(x)@a]
        if np.linalg.eigvalsh(matrices).min()<=0:
            continue
        count+=1
        vals=np.einsum("ai,kij,aj->ka",unit,np.linalg.inv(matrices),unit).max(axis=0)
        bound=np.einsum("ai,ij,aj->a",unit,y,unit)+tol*np.einsum("ai,ij,aj->a",abs(unit),abs(y),abs(unit))
        nxt=np.sqrt(np.outer(bound,vals))
        who[nxt<bounds]=idx
        bounds=np.minimum(bounds,nxt)
    assert count>0
    return unit,bounds,who


def planes(c,d,tol,lo,hi):
    # Variables are (1/v, D00, D01, D10, D11, s).
    tr=np.array([0.,1.,0.,0.,1.,0.])
    s=np.eye(6)[-1]
    a=[tr,-tr]
    b=[hi,-lo]
    k=np.log(2.)
    if lo==hi:
        raise ValueError("empty width")
    def chord(fn):
        slope=(fn(hi)-fn(lo))/(hi-lo)
        return slope,fn(lo)-lo*slope
    z,w=chord(lambda t:1/k if t==0 else (t/2)/np.tanh(k*t/2))
    a.extend([tr/2-s,s-(.5+z)*tr])
    b.extend([-1/k,w])
    for direction in (1,-1):
        if direction<0:
            unit,bounds,who=supports(d,c,tol)
        else:
            unit,bounds,who=supports(c,d,tol)
        m,n=chord(lambda t:np.exp(direction*k*t/2)/k)
        for v,bb in zip(unit,bounds):
            for u,rhs in zip(unit,bb):
                row=(s if direction>0 else s-tr)*(u@v)
                row[1:5]-=direction*np.outer(v,u).ravel()
                a.extend([row-rhs*m*tr,-row-rhs*m*tr])
                b.extend([rhs*n,rhs*n])
    return np.array(a),np.array(b)


def test(x,p,eps):
    keep=[]
    for s in product((-1,1),repeat=4):
        sig=np.array([1,*s,1])
        # |r - X0 - Xd*D| <= eps (r + |X0| + |Xd|*|D|)
        lhs=np.column_stack((np.ones(len(x)),-x[:,1:]))
        rhs=x[:,0]
        a=np.column_stack((np.vstack([lhs,-lhs])-eps*np.vstack([abs(lhs),abs(lhs)])*sig[:5],
                           np.zeros(2*len(x))))
        b=np.r_[rhs,-rhs]+eps*np.tile(abs(rhs),2)
        a=np.vstack([a,p[0]])*sig
        b=np.r_[b,p[1]]
        r=linprog(np.zeros(6),A_ub=a,b_ub=b,bounds=[(0,None)]*6,method="highs")
        assert r.status in (0,2)
        if r.success:
            assert np.max(a@r.x-b)<1.e-6
            keep.append((s,r.x*sig))
    return keep


def run(files):
    args=[load(Path(f)) for f in files]
    for rad in (2,3):
        c,d=[w[:,:2,:2] for w in paired(*args,rad)]
        x=np.vstack([matrix(v,rad)[:108,:5] for v in args])
        for tol in (.02,.05):
            lo,hi=trace_bounds(c,d,tol)
            lo=max(0,np.floor(100*lo)/100)
            hi=np.ceil(100*hi)/100
            p=planes(c,d,tol,lo,hi)
            print("radius",rad,"two point tolerance",tol,"trace",lo,hi)
            for eps in (.1,.15,.2,.25,.3):
                y=test(x,p,eps)
                print("ward",eps,"signs",[q[0] for q in y],flush=True)


if __name__=="__main__":
    run(sys.argv[1:])
