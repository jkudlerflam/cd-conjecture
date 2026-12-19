"""Verify the dissolved-marker graph and paths to every collision switch."""
from itertools import combinations, product
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from release import moves, permitted, transitions


def cuts(n,y,x):
    return {i-n-1: b=='0' for i,b in enumerate(y)} | {-1:False,0:True} | {
        i+1: b=='1' for i,b in enumerate(x)}


def allowed(q,active):
    return q[1]!=q[0]+1 or active[q[0]]


def physical(n,y,x,q):
    # Bits are on the edges between successive cuts.
    d = n+2
    bits = list("1"+y+"11"+x+"1")
    for j in range(min(q[0],0),max(q[0],0)):
        bits[j+d] = str(1-int(bits[j+d]))
    return "AAAA"+"".join(b+("A" if j==q[0] else "B" if j in q else "")
                          for j,b in enumerate(bits,1-d))


def graph(states,diag,w):
    idx = {s:i for i,s in enumerate(states)}
    adj = [[] for _ in states]
    rows,cols = [],[]
    for i,q in enumerate(states):
        for a in range(len(q)):
            for step in (-1,1):
                z = q[:a]+(q[a]+step,)+q[a+1:]
                if z in idx:
                    rows.append(i)
                    cols.append(idx[z])
                    adj[i].append(z)
    shape = (len(states),)*2
    A = sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=shape)
    return diag*sp.eye(len(states),format='csc')-w*A,adj


def sample(n,y,x,check=False):
    d = n+2
    active = cuts(n,y,x)
    positions = []
    for q in combinations(range(1-d,d),4):
        ok = allowed(q,active)
        if check:
            assert permitted(physical(n,y,x,q),1)==ok
        if ok:
            positions.append(q)
    w=1/4
    delta=w/(6*d*d)
    m=2*w+3*delta
    f2=w+2*delta
    one=list(combinations(range(1,d),1))
    two=list(combinations(range(1,d),2))
    k1,_=graph(one,m+delta,w)
    k2,_=graph(two,2*m+f2,w)
    k4,adj=graph(positions,4*m,w)
    s=spsolve(k1,np.eye(1,n+1)[0])
    t=spsolve(k2,np.array([s[j-1] if i==1 else 0 for i,j in two]))
    assert min(t)>0
    u=np.array([t[two.index(q[2:])] if q[:2]==(0,1) else 0. for q in positions])
    if check:
        for q,edges in zip(positions,adj):
            p=physical(n,y,x,q)
            assert {r for r,k,a in moves(p) if k=="hop"}=={
                physical(n,y,x,z) for z in edges}
            if q[:2]==(0,1):
                back=p.replace("1A1B","1AA1")
                assert back!=p and (back,1) in list(transitions(p))
    return u@spsolve(k4,u)


if __name__=="__main__":
    for n in (3,4,5):
        off, on = "0"*n,"1"*n
        checks = 0
        values = {}
        for y,x in product((off,on),repeat=2):
            values[y,x]=sample(n,y,x,True)
            checks+=1
        if n==3:
            for word in product("01",repeat=2*n):
                y,x="".join(word[:n]),"".join(word[n:])
                if (y,x) not in values:
                    sample(n,y,x,True)
                    checks+=1
        mixed = values[off,on]-values[on,on]-values[off,off]+values[on,off]
        assert mixed>0
        print(n,"physical graphs",checks,"mixed gain at tied prices", "%.10g"%mixed)
