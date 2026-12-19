"""Current tests on all placements, with the one calibration from neutral products."""
from itertools import combinations,product
import numpy as np
from calibrate import PAIRS,get


def residual(terms):
    scale=sum(abs(x) for x in terms)
    return sum(terms)/scale if scale else np.nan


def response(z,t):
    """Each row returns the participating positions, terms, and relative residual."""
    g={}
    for i,j in PAIRS:
        g[i,j]=g[j,i]=get(z,{i:1,j:1})+t*get(z,{i:2,j:2})
    def d(a,b,i,j):
        return get(z,{a:b,i:2,j:1})-get(z,{a:b,i:1,j:2})
    for a,b in product(range(4),(3,4)):
        i,j,k=[r for r in range(4) if r!=a]
        terms=tuple(np.sqrt(t)*d(a,b,r,s)/g[r,s] for r,s in [(i,j),(j,k),(k,i)])
        yield "cycle",(a,b),terms,residual(terms)
    for i,j in PAIRS:
        a,c=[r for r in range(4) if r not in (i,j)]
        for b,e in product((3,4),repeat=2):
            C=get(z,{a:b,c:e})
            def h(f):
                return get(z,{i:f,j:f,a:b,c:e})-C*get(z,{i:f,j:f})
            terms=((h(1)+t*h(2))*g[i,j],t*d(a,b,i,j)*d(c,e,i,j))
            yield "second",(i,j,b,e),terms,residual(terms)
