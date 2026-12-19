"""Explicit high-state graphs for both contact mechanisms. NumPy only."""
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "d5_double_wall_20261219"))
from walls import C, D, HARD, changes, code, edges, necklaces, ok, put, regular, runs

T = .2
Z = 9.
DELTA = 4*(T**-2-1)
ELL = np.sqrt(DELTA*(Z+2)/Z)
U = dict(zip(("0A","0B","A1","B1","1W"),
             np.sqrt(T)*np.array([1,1,1j,1,np.sqrt(2)])))
Y = {"0W":ELL, "W1":ELL*np.sqrt(Z)}


def outer(x, row, touch=False):
    out = defaultdict(complex)
    for i,p in edges(x):
        if p in row and (not touch or x[i-1] in C or x[(i+2)%len(x)] in C):
            for q,b in row.items():
                y = put(x,i,q)
                if regular(y):
                    out[y] += row[p]*b.conjugate()
    return out


def high_graph(start, top, stiff=0., b=0.):
    """At the top use lambda=1. Return diagonal part separately."""
    states, cols = [start], []
    mix = ("BW","WA",np.sqrt(Z)) if top else ("AA","BB",stiff**2/4-1)
    for x in states:
        col = defaultdict(float)
        p = Counter(q for _,q in edges(x))
        col[x] = (p["AB"]+Z*p["BW"]+p["WA"] if top else p["AA"]+p["BB"]+b*p["BA"])
        for y,w in changes(x,[mix]):
            if top or ok(y,HARD):
                col[y] += w
                if y not in states:
                    states.append(y)
        cols.append(col)
    mat = np.array([[c[y] for c in cols] for y in states])
    assert np.array_equal(mat, mat.T)
    return states, mat


@lru_cache(maxsize=20000)
def top_inverse(start, slow):
    states, mat = high_graph(start,True)
    val, vec = np.linalg.eigh(mat)
    assert min(val)>-1e-11
    zero = vec[:,val<1e-10]
    if slow:
        if zero.shape[1]:
            d = np.diag(np.diag(mat))
            inv = 2*Z*zero @ np.linalg.inv(zero.T @ d @ zero) @ zero.T
        else:
            inv = np.zeros_like(mat)
    else:
        assert np.linalg.norm(zero[0,:])<1e-11
        inv = np.linalg.pinv(mat,rcond=1e-11)
    return list(zip(states,inv[:,0]))


def first(x, slow):
    dst = "BW" if slow else "AB"
    row = {"0W":1.} if slow else Y
    out = outer(x,row)
    for i,p in edges(x):
        if p in row:
            for y,c in top_inverse(put(x,i,dst),slow):
                for j,q in edges(y):
                    if q==dst:
                        for r,a in row.items():
                            w = put(y,j,r)
                            if regular(w):
                                out[w] -= row[p]*c*a
    return out


def near(x,z=Z):
    total = 0
    for i,p in edges(x):
        if p=="0W":
            a,y=x[i-1],x[(i+2)%len(x)]
            total += 1 if a=="A" or y=="B" else z/(1+z) if a=="B" else 0
    return total


def price(x):
    if x=="W"*len(x):
        return 3*len(x)
    cost = 0
    for _,k,l,r in runs(x):
        a = (l in C)+(r in C)
        if k==1:
            cost += 1 if a else 5
        elif k==2:
            cost += 4 if a==1 else 0
        else:
            cost += 3*k+2-4*a
    return cost


def medium(x,a,b,m):
    """Direct inversion before either small parameter is sent to zero."""
    v = {p:np.sqrt(b)*w for p,w in U.items()}
    v["AW"] = np.sqrt(b)*2*np.sqrt(m)
    table = [("WW",p,a*np.sqrt(m)) for p in ("AA","BB")]
    table.extend((p,"BA",w) for p,w in v.items())
    row = dict(U,AW=2*np.sqrt(m))
    out = outer(x,row)
    p = Counter(q for _,q in edges(x))
    out[x] += m*(5*x.count("W")-2*p["WW"]-4*p["WB"]-4*p["AW"])
    for y,w in changes(x,table):
        if ok(y,HARD):
            states, mat = high_graph(y,False,a,b)
            for z,d in zip(states,np.linalg.solve(mat,np.eye(len(states))[0])):
                for u,c in changes(z,table):
                    if regular(u):
                        out[u] -= c*d*w
    return out


def limit(x,m):
    out = outer(x,dict(U,AW=2*np.sqrt(m)),True)
    out[x] += m*(price(x)-4*(x+x[:2]).count("AWB"))
    return out


def error(x,y):
    return max([abs(x.get(w,0)-y.get(w,0)) for w in x.keys()|y.keys()]+[0.])

def run(n):
    count=good=0
    errs=np.zeros(4)
    for x in necklaces(n):
        count += 1
        e = error(first(x,True),{x:near(x)})
        errs[0]=max(errs[0],e)
        assert e<1e-10,(x,first(x,True),near(x))
        assert (price(x)==0)==code(x)
        if code(x):
            good+=1
            e = error(first(x,False),{})
            errs[1]=max(errs[1],e)
            assert e<1e-9,(x,first(x,False))
        m=1.75
        target = limit(x,m)
        for j,a in enumerate([.02,.002]):
            e = error(medium(x,a,a*a,m),target)
            errs[j+2]=max(errs[j+2],e)
            assert e<100*a*a,(x,e,target)
    print(n,count,good,*("%.4g"%e for e in errs),flush=True)


if __name__=="__main__":
    print("length regular good contact_error R_on_good medium_.02 medium_.002")
    for n in range(5,9):
        run(n)
    for w,extra in [("A1WWB",0),("B0WWB",DELTA),("AWW0B",0),("AWW1A",DELTA)]:
        x="101"+w+"010"
        assert price(x)==4 and error(first(x,False),{x:extra})<1e-9
        print(w,round(price(x)+first(x,False)[x].real,10))
