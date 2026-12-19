"""Find small dual witnesses for the even states, using rationally padded cuts."""
import json
from itertools import product
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from dilation import load, matrix, paired, supports


def planes(c,d):
    tr=np.array([0.,1.,0.,0.,1.,0.])
    s=np.eye(6)[-1]
    a=[tr,-tr,tr/2-s,s-.6915*tr]
    b=[2.57,-.94,-1.442,1.316]
    tag=[["bound",i] for i in range(4)]
    for direction in (1,-1):
        unit,bounds,who=supports(*( (c,d) if direction==1 else (d,c) ),.05)
        m,n=(.931,1.125) if direction==1 else (-.276,1.303)
        for v,bb,ids in zip(unit,bounds,who):
            for u,rhs,idx in zip(unit,bb,ids):
                rhs=float(np.ceil(rhs*1.e7+1)/1.e7)
                row=(s if direction>0 else s-tr)*(u@v)
                row[1:5]-=direction*np.outer(v,u).ravel()
                for sign in (1,-1):
                    a.append(sign*row-rhs*m*tr)
                    b.append(rhs*n)
                    tag.append(["scale",direction,int(idx),v.tolist(),u.tolist(),rhs,sign])
    return np.array(a),np.array(b),tag


def find(c,d,x,eps=.2):
    p,q,tags=planes(c,d)
    lhs=np.column_stack((np.ones(len(x)),-x[:,1:]))
    rhs=x[:,0]
    tag=[["ward",i,k] for k in (1,-1) for i in range(len(x))]+tags
    dual=[]
    for s in product((-1,1),repeat=4):
        sig=np.array([1,*s,1])
        a=np.column_stack((np.vstack([lhs,-lhs])*sig[:5]-eps*np.vstack([abs(lhs),abs(lhs)]),
                           np.zeros(2*len(x))))
        b=np.r_[rhs,-rhs]+eps*np.tile(abs(rhs),2)
        a=np.vstack([a,p*sig])
        b=np.r_[b,q]
        res=linprog(b,A_ub=-a.T,b_ub=-np.full(6,1.e-6),A_eq=np.ones((1,len(b))),
                    b_eq=[1],bounds=(0,None),method="highs")
        assert res.success,(s,res.message)
        y=np.maximum(res.x.round(11),0.)
        print(s,len(y.nonzero()[0]),min(y@a),y@b,flush=True)
        assert min(y@a)>1.e-7 and y@b<0
        dual.append([s,[[float(y[j]),*tag[j]] for j in y.nonzero()[0]]])
    return dual


if __name__=="__main__":
    args=[load(Path(f)) for f in sys.argv[1:]]
    c,d=[a[:,:2,:2] for a in paired(*args,3)]
    x=np.vstack([matrix(a)[:108,:5] for a in args])
    dual=find(c,d,x)
    data=dict(small=c.tolist(),big=d.tolist(),design=x.tolist(),dual=dual)
    Path("witness.json").write_text(json.dumps(data,separators=(",",":"))+"\n")
