"""Two-sided five-run release, including the one-marker return."""
from fractions import Fraction as F
from itertools import product
import numpy as np
from coherent import reward, quad, metric, c
from guards import groups, permitted
from walks import moves
from spacing import table, component


def schedule(N):
    w=F(40,63)
    gap=w/(8*(N+4)**3)
    p=F(10,21)-gap
    m=2*w+4*gap
    z=m+2*gap
    for k in range(1,12):
        E=m+(k-1)*p-reward(k)
        assert E==0 if k==5 else E>=2*gap
        if k==3:
            assert E==2*gap
    return z,w,gap,gap


def price(N):
    z,w,h,l=schedule(N)
    t=N+1
    b=N+7
    g=table(z,w,h,l,3*b-6)
    inc={i:g[i+1]-g[i] for i in range(max(g))}
    a=(inc[t-1]+inc[t])/2
    r=(inc[t-1]-inc[t])/2
    nu=g[t]-b*a
    assert inc[t]>=(1-F(1,3*(N+4)))/(w*(N+3)*(N+4))
    assert r>=1/(24*w*(N+4)**3)
    for slope in (a-r/2,a+r/2):
        excess=lambda y:g[t]-g[y]+slope*(y-t)
        for y in g:
            assert excess(y)>=r*abs(y-t)/2
            if y>t:
                assert excess(y)>=slope*F((y-t)*(y-t-1),y+3)
        for J in (2,3):
            y=J*b-6
            assert excess(y)>1/(w*(y+2))
    return nu,a,r


def release(x):
    for r in groups(x):
        if len(r)!=5:
            continue
        for v,sign in (("B1AAA",-1),("AAA1B",1)):
            y=list(x)
            for i,d in zip(r,v):
                y[i]=d
            z="".join(y)
            assert permitted(z,1)
            yield z,sign


def restore(x):
    for r in groups(x):
        if len(r)!=3:
            continue
        for i,j in ((r[0]-2,r[0]-1),(r[-1]+2,r[-1]+1)):
            a,b=i%len(x),j%len(x)
            if x[a]+x[b]!="B1":
                continue
            z=list(x)
            z[a]=z[b]="A"
            y="".join(z)
            if permitted(y,1) and all(len(q)==5 for q in groups(y)):
                yield y


def layouts():
    checked=0
    for n in (1,2,3):
        for gaps in product(("1","11","101","111","1001"),repeat=n):
            x="".join("AAAAA"+g for g in gaps)
            starts=list(release(x))
            assert len(starts)==2*n
            for y,_ in starts:
                seen={y}
                todo=[y]
                for z in todo:
                    for v in restore(z):
                        assert any(a==z for a,s in release(v))
                        if n>1:
                            assert groups(v)==groups(x)
                        else:
                            i=groups(v)[0][0]
                            assert i in (0,2,len(x)-2)
                    for v,_,_ in moves(z):
                        if v not in seen:
                            todo.append(v)
                            seen.add(v)
            checked+=1
    print(checked,"layouts with single and shared guards, all release and return sites")


def inverse(d):
    z,w,h,l=schedule(max(1,d-1))
    bits,states=component(d)
    # Fixed shortened AAA, both guards, head on the d-bit gap.
    idx={s:j for j,s in enumerate(states)}
    H=np.eye(len(idx),dtype=complex)*float(z)
    inj=[[],[]]
    for j,y in enumerate(states):
        for v,t,a in moves(y):
            H[idx[v],j]+=float({"hop":w,"R":h,"L":l}[t])*a
    assert np.linalg.norm(H-H.conj().T)==0
    for x in bits:
        inj[0].append(idx["AAA1B"+x+"1"])
        inj[1].append(idx["AAA1"+x+"B1"])
    order=inj[0]+inj[1]
    V=np.zeros((len(states),len(order)))
    V[order,np.arange(len(order))]=1
    G=V.T@np.linalg.solve(H,V)
    g=table(z,w,h,l,d)[d]
    n=len(bits)
    for sub in (G[:n,:n],G[n:,n:]):
        assert np.linalg.norm(sub-float(g)*np.eye(n))<1.e-10
    sv=np.linalg.svd(G[:n,n:],compute_uv=False)[0]
    assert sv<=float(1/(w*(d+2)))+1.e-12
    print("bits",d,"corner %.8g bound %.8g"%(sv,1/(float(w)*(d+2))))


if __name__=="__main__":
    H=metric(3)
    assert quad([-2*c]*3,H,[1,0,0])==F(-2,7)
    assert quad([-2*c]*3,H,[0,0,-1])==F(2,7)
    layouts()
    for d in range(7):
        inverse(d)
    print("N nu slope slack width")
    for N in range(1,65):
        nu,a,r=price(N)
        if N in (1,2,4,8,16,32,64):
            print(N,*("%.9g"%float(v) for v in (nu,a,r,(N+7)*r)))
