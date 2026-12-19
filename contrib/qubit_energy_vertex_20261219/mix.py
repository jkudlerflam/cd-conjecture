"""Closed two-probe bases in each conjugation sector of the strip test."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from ward import load, parts


def matrix(args,radius=3):
    g,d,l,r,p=parts(*args,radius,separate=True)
    rows=[]
    for i,j in np.ndindex(4,4):
        if i//2!=j//2:
            continue
        w=np.zeros((27,9))
        w[:,0]=d[...,i,j].ravel()
        for a in (0,1):
            w[:,1+2*i+a]+=l[...,2*(i//2)+a,j].ravel()
            w[:,1+2*j+a]+=r[...,i,2*(j//2)+a].ravel()
        rows.append(w/g[...,i,j].ravel()[:,None])
    return np.concatenate(rows)


def describe(x,w):
    y=x@w
    print("relative RMS max independent",np.mean((1-y)**2)**.5,max(abs(1-y)),
          max(abs(1-y)/(1+abs(x)@abs(w))))
    print("speed",w[0])
    for k in (1,5):
        a=w[k:k+4].reshape(2,2)/w[0]
        print("dimension action",a.ravel(),"eigen",np.linalg.eigvals(a))


def frozen(x,bounds=None):
    obj=np.r_[np.zeros(9),1.]
    a,b=np.column_stack((np.vstack([x,-x]),-np.ones(2*len(x)))),np.repeat([1.,-1.],len(x))
    if bounds is not None:
        for i,(lo,hi) in enumerate(bounds):
            tr=np.zeros(10)
            tr[[1+4*i,4+4*i]]=1
            v=np.eye(10)[0]
            a=np.vstack([a,tr-hi*v,lo*v-tr])
            b=np.r_[b,0,0]
    res=linprog(obj,A_ub=a,b_ub=b,bounds=[(0,None)]+[(None,None)]*8+[(0,None)],method="highs")
    assert res.success
    dual=-res.ineqlin.marginals
    assert min(dual)>-1.e-8 and abs(res.fun+dual@b)<1.e-7
    return res.x[:9]
