"""Minimax rank-one fit of the even/odd four-current blocks, with exact witnesses."""
from fractions import Fraction as F
from itertools import combinations,product
import csv
import json
from pathlib import Path
import sys

import numpy as np
import moments


def positions(flat):
    return tuple(0 if i==0 else ((i-1)%4)//2+1 for i in flat)


def rows():
    saved=set(moments.required())
    for seq in np.ndindex((9,)*4):
        p=positions(seq)
        if (p.count(1),p.count(2)) in [(2,0),(0,2),(2,2)] and seq not in saved:
            yield seq


def extra(base,source=None):
    path=base+"-extra.csv"
    z=moments.load(base+".csv")
    if source is not None:
        with np.load(source,allow_pickle=False) as a:
            data=a["table"]
            meta=json.loads(str(a["extra"]))
            assert meta["probes"]==list(moments.PROBES)
            tag,h,r=Path(base+".txt").read_text().splitlines()[0].split()
            assert (meta["tag"],meta["source_sha256"],meta["record_sha256"])==(tag,h,r)
            assert all(z[q]==data[q] for q in moments.required())
        with open(path,"w",newline="") as f:
            w=csv.writer(f,lineterminator="\n")
            w.writerow(["x1","x2","x3","x4","centered"])
            w.writerows([*q,repr(float(data[q]))] for q in rows())
    with open(path,newline="") as f:
        c=csv.reader(f)
        assert next(c)==["x1","x2","x3","x4","centered"]
        for q,s in zip(rows(),c,strict=True):
            assert tuple(map(int,s[:4]))==q
            z[q]=float(s[4])
            if source is not None:
                assert z[q]==data[q]
    return z


def block(t,even):
    # Four positions in spatial order, with two even and two odd probe slots.
    seq=even+tuple(j for j in range(4) if j not in even)
    a,b=[1,2,5,6],[3,4,7,8]
    T=t.transpose(seq)
    x=T[np.ix_(a,a,[0],[0])].ravel()
    y=T[np.ix_([0],[0],b,b)].ravel()
    M=T[np.ix_(a,a,b,b)].reshape((16,16))
    assert np.all(M*np.outer(x,y)>0)
    return [[F(float(z))/(F(float(u))*F(float(v))) for v,z in zip(y,line)]
            for u,line in zip(x,M)]


def edges(R,pairs):
    p=len(R)
    q=len(R[0])
    terms=[(i,p+j,x) for i,line in enumerate(R) for j,x in enumerate(line)]
    if pairs:
        terms.extend((i,p+q,F(1)) for i in range(p))
        terms.extend((p+q,p+j,F(1)) for j in range(q))
    return terms,p+q+int(pairs)


def fit(R,pairs):
    terms,n=edges(R,pairs)
    u,v,y=map(np.array,zip(*terms))
    h=np.log(y.astype(float))
    def graph(e):
        G=np.full((n,n),np.inf)
        G[v,u]=h+np.log1p(e)
        G[u,v]=-h-np.log1p(-e)
        return G
    def potentials(e):
        G=graph(e)
        z=np.zeros(n)
        for _ in range(n):
            w=np.minimum(z,np.min(G+z[:,None],axis=0))
            if np.array_equal(z,w):
                return True,z
            z=w
        return False,z
    l,r=0.,.95
    assert potentials(r)[0]
    for _ in range(38):
        m=(l+r)/2
        if potentials(m)[0]:
            r=m
        else:
            l=m
    # Upper witness. Verify every multiplicative difference constraint as rationals.
    hi=F(round(r*10**9)+2,10**9)
    z=[F(float(x)) for x in np.exp(potentials(r+5.e-10)[1])]
    for i,j,x in terms:
        assert (1-hi)*x*z[j]<=z[i]<=(1+hi)*x*z[j]
    lo=max(F(0),F(round(l*10**9)-2,10**9))
    if not lo:
        return float(lo),float(hi),0
    # Lower witness. Find a directed cycle and verify its product is below one.
    G=graph(float(lo))
    weight={}
    for i,j,x in terms:
        weight[j,i]=(1+lo)*x
        weight[i,j]=1/((1-lo)*x)
    parents=np.full(n,-1,dtype=int)
    z=np.zeros(n)
    for _ in range(n):
        w=G+z[:,None]
        m=np.min(w,axis=0)
        changed=np.flatnonzero(m<z)
        parents[changed]=np.argmin(w[:,changed],axis=0)
        z[changed]=m[changed]
    assert len(changed)
    i=int(changed[0])
    seen=[]
    while i not in seen:
        assert i>=0
        seen.append(i)
        i=int(parents[i])
    cycle=seen[seen.index(i):]
    prod=F(1)
    for j in cycle:
        prod*=weight[int(parents[j]),j]
    assert prod<1
    return float(lo),float(hi),len(cycle)


def main():
    for base in ("even128","even256","odd256"):
        t=extra(base)
        print(base,"max_error   free_pair_fit[lo,hi] cycle   measured_pair_fit[lo,hi] cycle")
        for seq in combinations(range(4),2):
            R=block(t,seq)
            err=max(abs(x-1) for row in R for x in row)
            tag="".join("E" if i in seq else "O" for i in range(4))
            print(tag,"%.7f"%float(err),
                  *["[%.9f %.9f] %d"%fit(R,b) for b in (False,True)])


if __name__=="__main__":
    if len(sys.argv)==3:
        extra(*sys.argv[1:])
    else:
        main()
