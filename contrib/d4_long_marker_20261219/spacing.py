"""Exact finite spacing and physical one-head returns for a four-letter tape."""
from fractions import Fraction as F
from itertools import product
import numpy as np
from guards import permitted, pair, groups, replace
from walks import moves


def table(z,w,h,l,maximum):
    a = u = F(0)
    out = {-1:F(0)}
    for k in range(maximum+1):
        x = z-w*w*a
        y = h*h+l*l+w**4*u
        D = x*x-y
        assert D>0
        a,u = x/D,y/D**2
        out[k] = a
    return out


def params(N):
    w = F(2,9)
    d = w/(6*(N+2)**2)
    m = 2*w+3*d
    p = F(8,9)-d
    assert m+p*3==F(10,9)+2
    assert m+p*2-F(20,9)==d
    return p,m,d,w,d,d


def price(N,maximum):
    p,m,d,w,h,l = params(N)
    g = table(m+d,w,h,l,maximum)
    inc = {j:g[j+1]-g[j] for j in range(-1,maximum)}
    slope = (inc[N-1]+inc[N])/2
    slack = (inc[N-1]-inc[N])/2
    nu = g[N]-(N+6)*slope
    assert slack>=1/(24*w*(N+3)**3)
    for j in range(maximum):
        assert 0<inc[j]<=F((j+2)**2,(j+3)**2)*inc[j-1]
    for j in g:
        assert nu-g[j]+(j+6)*slope>=slack*abs(j-N)
    return nu,slope,slack,g


def release(x):
    for i in range(len(x)):
        a = pair(x,i)
        if a not in ("A1","1B"):
            continue
        y = replace(x,i,"1B" if a=="A1" else "A1")
        if permitted(y,1):
            yield y


def ground(x):
    return permitted(x,1) and all(len(r)==4 for r in groups(x)) and "1" in x


def component(d):
    # A shorter marker followed by a head at one of d+1 cuts.
    data = ["".join(x) for x in product("01",repeat=d)]
    states = ["AAA1"+x[:i]+a+x[i:]+"1" for x in data for i in range(d+1) for a in "AB"]
    return data,states


def compare(d):
    N = max(d,2)
    _,m,gap,w,h,l = params(N)
    g = table(m+gap,w,h,l,d)[d]
    data,states = component(d)
    idx = {x:i for i,x in enumerate(states)}
    H = (float(m+gap))*np.eye(len(states),dtype=complex)
    V = np.zeros((len(states),len(data)),complex)
    scale = {"hop":float(w),"R":float(h),"L":float(l)}
    for j,x in enumerate(data):
        y = "AAAA1"+x+"1"
        for z in release(y):
            V[idx[z],j]+=1
    for j,y in enumerate(states):
        for z,op,a in moves(y):
            H[idx[z],j]+=scale[op]*a
        assert {z for z in release(y) if ground(z)}=={
            "AAAA1"+data[i]+"1" for i in np.flatnonzero(V[j])}
    assert np.linalg.norm(H-H.conj().T)==0.
    G = V.T@np.linalg.solve(H,V)
    assert np.linalg.norm(G-float(g)*np.eye(len(data)))<1.e-10
    print(d,len(data),len(states),"all physical return entries within 1e-10")


def overlapping():
    trials = 0
    for n in (1,2,3):
        for gaps in product(("1","11","101","111","1001"),repeat=n):
            x = "".join("AAAA"+g for g in gaps)
            first = list(release(x))
            assert len(first)==sum(len(s)>=2 for s in gaps)
            candidates = set()
            for y in first:
                front = [y]
                seen = {y}
                for z in front:
                    candidates.update(v for v in release(z) if ground(v))
                    for v,_,_ in moves(z):
                        if v not in seen:
                            seen.add(v)
                            front.append(v)
            assert (x in candidates)==bool(first)
            assert all(groups(z)==groups(x) for z in candidates)
            trials+=1
    print(trials,"layouts including shared guards, no competing return layout")


if __name__=="__main__":
    overlapping()
    for d in range(7):
        compare(d)
    print("N nu slope slack width")
    for N in range(1,65):
        nu,slope,slack,g = price(N,2*N+3)
        if N in (1,2,4,8,16,32,64):
            print(N,*("%.10g"%float(a) for a in (nu,slope,slack,(N+6)*slack)))
