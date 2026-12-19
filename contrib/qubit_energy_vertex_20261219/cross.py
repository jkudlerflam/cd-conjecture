"""Common velocity from both mixed and diagonal strip vertices."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from ward import parts, load
from common import solution


def data(args, radius=3, diag=False):
    g,d,l,r,p = parts(*args,radius,separate=True)
    rows=[]
    for i,j in np.ndindex(4,4):
        if i//2!=j//2 or (diag and i!=j):
            continue
        w=np.zeros((27,5))
        w[:,0]=d[...,i,j].ravel()
        w[:,1+i]+=l[...,i,j].ravel()
        w[:,1+j]+=r[...,i,j].ravel()
        rows.append((i,j,g[...,i,j].ravel(),w))
    return rows


def design(rows):
    g=np.concatenate([r[2] for r in rows])
    a=np.vstack([r[3] for r in rows])
    assert min(abs(g))>0
    return a/g[:,None]


def solve(x,eps,lo,hi):
    # Both sides of |1-Xw| <= eps (1+|X|w), for w>=0.
    a=np.vstack([x,-x])-eps*np.vstack([abs(x),abs(x)])
    b=np.repeat([1+eps,eps-1],len(x))
    if lo:
        a=np.vstack([a,np.column_stack([np.full(4,lo),-np.eye(4)])])
        b=np.r_[b,np.zeros(4)]
    if np.isfinite(hi):
        a=np.vstack([a,np.column_stack([np.full(4,-hi),np.eye(4)])])
        b=np.r_[b,np.zeros(4)]
    result=linprog(np.zeros(5),A_ub=a,b_ub=b,bounds=[(0,None)]*5,method="highs",
                   options={"primal_feasibility_tolerance":1e-9})
    if result.success:
        assert np.max(a@result.x-b)<2e-8
        return result.x
    assert result.status==2,result.message


def optimum(rows,lo=0.,hi=np.inf):
    x=design(rows)
    a,b=0.,.999999
    for _ in range(33):
        e=(a+b)/2
        if solve(x,e,lo,hi) is None:
            a=e
        else:
            b=e
    w=solve(x,b+5e-9,lo,hi)
    err=abs(1-x@w)/(1+abs(x)@w)
    assert abs(max(err)-b)<2e-6 and w[0]>0
    return b,w,err


def certificate(rows,eps):
    x=design(rows)
    a=np.vstack([x,-x])-eps*np.vstack([abs(x),abs(x)])
    b=np.repeat([1+eps,eps-1],len(x))
    # A positive combination of the inequalities with strictly
    # positive left coefficients and negative right side.
    res=linprog(b,A_ub=-a.T,b_ub=-np.full(5,1.e-6),A_eq=np.ones((1,len(b))),
                b_eq=[1],bounds=(0,None),method="highs")
    assert res.success
    y=np.maximum(res.x.round(11),0.)
    assert min(y@a)>9.e-7 and y@b<0
    print("infeasible",eps,"min coefficient",min(y@a),"rhs",y@b)
    for k in np.flatnonzero(y):
        j,q=divmod(k%len(x),27)
        print("  mult",y[k],"sign",1 if k<len(x) else -1,"ij",*rows[j][:2],
              "row",q,"X",*x[k%len(x)])


def run(path):
    raw=load(path)
    for rad in (2,3):
        rows=data(raw,rad)
        print("radius",rad,"pair range of abs(G) / geometric mean of same-geometry diagonals")
        for i,j,g,w in rows:
            if i==j:
                continue
            aa,bb=[next(abs(r[2]) for r in rows if r[:2]==(k,k)) for k in (i,j)]
            x=abs(g)/np.sqrt(aa*bb)
            print(str(i)+str(j),min(x),max(x))
        for lo,hi in [(1,1),(.8,1.2),(.5,1.5),(0,2),(0,np.inf)]:
            if rad==3:
                diag=data(raw,rad,True)
                d=design(diag).reshape(4,27,5)
                b=d[:,:,1:].sum(axis=-1)
                assert abs(solution(d[:,:,0],b,(lo,hi))[0]-optimum(diag,lo,hi)[0])<1e-6
            val,w,err=optimum(rows,lo,hi)
            ii=np.flatnonzero(err>val-1.e-6)
            supports=sorted(set("".join(map(str,rows[k//27][:2])) for k in ii))
            print("limits",lo,hi,"error speed dimensions",*(f"{a:.7g}" for a in [val,w[0],*w[1:]/w[0]]),"tight",*supports)
        if rad==3:
            certificate(rows,np.floor(val*1000)/1000)


if __name__=="__main__":
    for name in sys.argv[1:]:
        run(Path(name))
