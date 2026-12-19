"""Neutral and response comparison on uploaded moment selections."""
from fractions import Fraction as Q
from itertools import chain
import sys
import numpy as np
from calibrate import bound,geometries,neutral
from inspect_phase import load,summary
from response import response


def comparison(data):
    g=list(chain.from_iterable(geometries(d) for d in data))
    t,ub,n=bound([r for loc,d in g for r in neutral(d)])
    print("joint",len(g),f"t {float(t):.10f} lambda {float(ub):.10f}",n)
    lo,hi=Q(0),Q(1,2)
    for _ in range(32):
        m=(lo+hi)/2
        if (1+m)**3<(ub-Q(1,10**9))*(1-m)**4:
            lo=m
        else:
            hi=m
    print("necessary relative change > %.8f"%(int(lo*10**8)/10**8))
    if len(data)>1:
        return
    vals=[]
    tests={"across":[],"same":[],"scale_across":[],"scale_same":[]}
    for loc,z in g:
        u,x,_=bound(neutral(z))
        vals.append((float(u),float(x)))
        if not any(loc):
            print("matched 0000",f"{float(u):.10f} {float(x):.10f}")
        for mode,ids,terms,rel in response(z,float(t)):
            if mode!="second" or ids[-2:]!=(4,4):
                continue
            key="same" if ids[:2] in [(0,1),(2,3)] else "across"
            tests[key].append(abs(rel))
            tests["scale_"+key].append(sum(abs(y) for y in terms))
    print("individual lambda",summary([x[1] for x in vals]))
    for key,a in tests.items():
        print("D2",key,len(a),summary(a))


if __name__=="__main__":
    tables=[]
    for name in sys.argv[1:]:
        print(name)
        tables.append(load(name))
        comparison([tables[-1]])
    comparison(tables[-2:])
    comparison(tables)
