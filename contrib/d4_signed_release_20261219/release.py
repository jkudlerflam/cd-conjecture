"""Physical-word tests for the signed release and the first two returns."""
import sys
from itertools import product
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'d4_long_marker_20261219'))
from guards import permitted, pair, replace, groups
from walks import moves
from spacing import params, component


def transitions(x, sign=-1):
    for i in range(len(x)):
        a = pair(x,i)
        if a in ("A0","A1","0B","1B"):
            bit = a[1] if a[0]=="A" else a[0]
            y = replace(x,i,bit+"B" if a[0]=="A" else "A"+bit)
            if permitted(y,1):
                yield y, 1 if bit=="1" else sign


def scan(n):
    count = 0
    for y in product("01AB",repeat=n):
        if "0" not in y or "B" not in y and "A" not in y:
            continue
        x = "".join(y)
        if not permitted(x,1):
            continue
        for z,c in transitions(x):
            if c>0:
                continue
            assert [g for g in groups(x) if len(g)>1]==[g for g in groups(z) if len(g)>1]
            assert len(groups(x))==len(groups(z))
            assert (x,-1) in list(transitions(z))
            count += 1
    return count


def matrices(n,hfactor,sign):
    p,m,gap,w,h,l = map(float, params(n))
    h *= hfactor
    l *= hfactor
    b,words = component(n)
    index = {x:i for i,x in enumerate(words)}
    rows,cols,vals = [],[],[]
    W = sp.lil_matrix((len(words),len(words)),dtype=float)
    for j,x in enumerate(words):
        for y,k,c in moves(x):
            rows.append(index[y])
            cols.append(j)
            vals.append(c*{"hop":w,"L":l,"R":h}[k])
        for y,v in transitions(x,sign):
            if y in index:
                W[index[y],j] += v
    H = sp.csc_matrix((vals,(rows,cols)),shape=W.shape)+(m+gap)*sp.eye(len(words))
    U = np.zeros((len(words),len(b)))
    for j,x in enumerate(b):
        for y,c in transitions("AAAA1"+x+"1",sign):
            U[index[y],j] += c
    assert abs(H-H.conj().T).sum()==0 and abs(W-W.T).sum()==0
    return b,H,W.tocsc(),U


def residual(x):
    return np.max(abs(x-np.eye(len(x))*np.trace(x)/len(x)))


def prediction(n):
    _,m,gap,w,h,l = map(float, params(n))
    z = m+gap
    a = u = 0.
    for _ in range(n):
        x,y = z-w*w*a,h*h+l*l+w**4*u
        a,u = x/(x*x-y),y/(x*x-y)**2
    c = 1/((z-w*w*a)**2-h*h-l*l-w**4*u)
    return -w*c*c*h*(a*(z-w*w*a)+2*w*w*u)


def compare(n):
    orig = None
    for sign in (0,-1):
        b,H,W,U = matrices(n,1,sign)
        r = spsolve(H,U)
        third = r.conj().T@(W@r)
        coef = sum((2*int(x[0])-1)*third[i,i].real for i,x in enumerate(b))/len(b)
        if sign==0:
            assert coef<0 and abs(coef-prediction(n))<1e-11
            orig = coef
        else:
            R = U.T@spsolve(H+0.013*W,U)
            assert residual(third)<1e-11 and residual(R)<1e-11
    print(n, "old X1 coefficient", round(orig,9), "both new scalar tests below 1e-11")


if __name__=="__main__":
    print("extra directed transitions by ring length 5-8",*[scan(i) for i in range(5,9)])
    for n in range(1,7):
        compare(n)
