"""Fix both amplitude ratios on pair data, then inspect mixed four-point rows."""
from itertools import product
from pathlib import Path
import sys
import numpy as np
from calibrate import geometries,neutral,bound
from inspect_spans import read
from span_fit import groups,fit


def check(tab):
    _,B,r,_,_=fit(list(groups(tab,[2],[0])))
    _,K,_,s,_=fit(list(groups(tab,[2],[2])))
    print(f"pair error B {B:.10f} K {K:.10f} r_B {r:.10g} r_K {s:.10g}")
    predict(tab,r,s)
    ratio=round(r/s,8)
    rows=mixed(tab,ratio)
    t,u,_=bound(rows)
    print("mixed",len(rows),"axis %.8f t %.10f lambda %.10f"%(ratio,t,u))


def predict(tab,r,s):
    for k in (0,2,4):
        result=[]
        for key,row in groups(tab,[4],[k]):
            y=np.array([float(a)/r**j/s**l for j,l,a in row])
            assert np.all(y*y[0]>0)
            v=np.abs(y)
            e=(max(v)-min(v))/(max(v)+min(v))
            result.append((e,max(abs(y/y[0]-1))))
        print(k,"free amplitude %.10f anchored %.10f"%
              tuple(np.max(result,axis=0)))


def mixed(tab,ratio):
    rows=[]
    for loc,z in geometries(tab):
        for span in product((0,1),repeat=4):
            sub=z[np.ix_(*[[0,1+2*i,2+2*i] for i in span])]
            for axis,bit in enumerate(span):
                if bit:
                    ix=[slice(None)]*4
                    ix[axis]=2
                    sub[tuple(ix)]*=ratio
            rows.extend(neutral(sub))
    return rows


if __name__=="__main__":
    for name in sys.argv[1:]:
        print(Path(name).name)
        tab=read(name)
        check(tab)
        if len(tab)==9:
            print("0000")
            check(tab[:5,:5,:5,:5])
