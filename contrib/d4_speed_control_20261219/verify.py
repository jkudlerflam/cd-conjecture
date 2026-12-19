"""Dyadic centers, crossing polynomials and a local inverse certificate."""
from pathlib import Path
import json
import sys

from flint import arb, arb_mat, arb_poly, ctx, fmpq

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/"d4_crossings_20261219"))
import cross as C
import bezout as bz


def path(n,h,m,field,back=False,z=None):
    u,v,w,r=h
    if back:
        v,w=w,v
    delta=u*r-w*v
    rows=[]
    for j in range(n+1):
        y=z-field*(n-2*j if back else 2*j-n)
        if j:
            p=(a+b)*(u*u)+(a-b)*(v*v)
            q=(a+b)*(w*w)+(a-b)*(r*r)
            P,Q=(p+q)*.5,(p-q)*.5
            t=(a+b)*(u*w)+(a-b)*(v*r)
            V=[i*delta for i in V]+[t]
            a,b=y*D-P,D*m+Q
            prev,D=D,(y*y-m*m)*D-(y*P+Q*m)*2+prev*(delta*delta)
        else:
            prev,D,a,b,V=arb_poly([1]),y*y-m*m,y,arb_poly([m]),[]
        rows.append((D,a,[b]+(V[::-1] if back else V)))
    return rows[::-1] if back else rows

def transfer(x,n):
    h,m,field,g,eta=x[:4],*x[4:]
    pol=arb_poly([0,1])
    rows=path(n,h,m,field,z=pol)
    rev=path(n,h,m,field,True,pol)
    D=rows[-1][0]
    z=bz.ground(rows,10)
    u=[v(z)/rev[0][1](z) for v in rev[0][2]]
    assert 1+u[0]>0
    W,T=C.frame(n,h,z,rev,u)
    def channel(g):
        b=g/2
        a=z-b
        q=bz.quotient(D,a,b)
        H=bz.matrix(q)
        def terminal(row,M):
            _,A,V=row
            p=2*A(z)/D.derivative()(z)
            assert p>0
            U=arb_mat([[p*M[i,j] for i in range(n+1)] for j in range(1,n+1)])
            Z=[bz.quotient(v,a,b) for v in V]
            return U*arb_mat([[v[i] for i in range(q.degree())] for v in Z])
        L=terminal(rev[0],W)
        R=terminal(rows[-1],T)
        out=arb_mat(n,n)
        for parity in (0,1):
            ix=range(parity,q.degree(),2)
            G=arb_mat([[H[i,j] for j in ix] for i in ix])
            def pick(B):
                return arb_mat([[B[i,j] for i in range(n)] for j in ix])
            out+=pick(R).transpose()*G.solve(pick(L))
        return out
    B=channel(arb(0))
    if not eta.is_zero():
        B+=channel(g)*eta
    return B
WALL={6:0,8:0,10:fmpq(-3,2),12:fmpq(-27,20)}
PRICE={
    6:(fmpq(47,40),fmpq(33,1000)),
    8:(fmpq(2460000000000000000000,1526091999276625754690),
       fmpq(29180000000000000000,1526091999276625754690)),
    10:(fmpq(1699,1000),fmpq(11,1000)),
    12:(fmpq(4209,2500),fmpq(7,1000))}
CENTERS={6:[.5],8:[.25,.75],10:[.25,.75],12:[.125,.5,.875]}
FREE={6:[1,2,3],8:[1,2,3,4],10:[1,2,3,4,6],12:[1,2,3,4,5,6]}


def example(n):
    x=json.loads(Path(__file__).with_name("centers.json").read_text())[str(n)]
    return [arb(v)*arb(2)**(-2100) for v in x]+[arb(WALL[n])]


def spacing(x,n,prices=PRICE):
    h,m,field,g=x[:4],*x[4:7]
    assert abs(h[0])==1 and h[0]*h[3]*h[1]*h[2]<0
    assert max(abs(i) for i in x)<2 and g>arb('.001')
    mu,s=map(arb,prices[n])
    eps=arb(10)**(-8)
    # Cost slack for an absolute eps box of the free variables.
    assert s>abs(field)+eps
    rows=path(n,h,m,field,z=arb_poly([0,1]))
    z=bz.ground(rows,10)
    assert z+mu+s*(n+4)+(5+n)*eps<0
    cap=abs(m)+2*sum(v*v for v in h).sqrt()+5*eps
    k=0
    while cap+k*(abs(field)+eps)>=mu+s*(k+4):
        if k!=n:
            y=-mu-s*(k+4)+(5+k)*eps
            assert all(D>0 and a<0 for D,a,V in C.path(k,h,m,field,z=y)),k
        k+=1
    prev,below=arb(1),0
    for p,a,v in C.path(n,h,m,field,z=z+arb('.1')):
        assert not p.contains(0)
        if p*prev<0: below+=1
        else:
            assert not a.contains(0)
            below+=2*int(a*prev>0)
        prev=p
    assert below==1
    D,A,V=path(n,h,m,field,True,arb_poly([0,1]))[0]
    weight=(A(z)+V[0](z))/D.derivative()(z)
    assert weight>arb(1)/200
    print('price',prices[n][0],'slope',prices[n][1],'E',z.str(13),
          'tail',k,'left weight',weight.str(8))


def poly(B):
    # Reciprocal interpolation, eq. (26) of the common-speed test.
    n=B.nrows()
    m=n//2
    nodes=list(range(1,m+2))
    xs=[-arb((1-z)**2)/(4*z) for z in nodes]
    P=arb_mat([[x**j for j in range(m+1)] for x in xs]).inv()
    assert all(sum(abs(i) for i in r)<10**10 for r in P.tolist())
    vals=[]
    for z in nodes:
        p=(B+B.transpose()*z).charpoly()
        vals.append([p[0]/(4*z)**m,-p[1]/((1+z)*(4*z)**(m-1))])
    T=P*arb_mat(vals)
    assert T[m,1].contains(0)
    return [T[i,0] for i in range(m+1)],[T[i,1] for i in range(m)]


def target(n):
    x=arb_poly([0,1])
    p=arb_poly([1]) if n%4==0 else x
    for y in CENTERS[n]:
        p*= (x-y)**2
    return p.coeffs()


def norm(v):
    return max(abs(t) for t in v)


def check(n,x=None,prices=PRICE,free=FREE):
    if x is None:
        x=example(n)
    print('n',n,'controls',*(t.str(10) for t in x))
    spacing(x,n,prices)
    goal=target(n)
    assert goal[-1]==1 and norm(goal)<=64
    def F(y):
        q,d=poly(transfer(y,n))
        return [a-q[-1]*b for a,b in zip(q[:-1],goal)],q,d
    f,q,d=F(x)
    assert norm(f)<arb(10)**(-620)
    print('residual < 1e-620, leading',q[-1].str(12),'trace constant',d[0].str(12))
    print('relative trace',*(v.str(7) for v in [j/d[0] for j in d[1:]]))
    assert abs(q[-1])>arb('1e-210') and abs(d[0])>arb('1e-210')
    assert 1+sum(min(arb(0),(j/d[0]).lower()) for j in d[1:])>arb('.1')
    assert d[-1]/d[0]<arb('.5')
    h=arb(2)**(-1450)
    cols=[]
    for i in free[n]:
        y=x.copy()
        y[i]+=h
        v=F(y)[0]
        cols.append([(a-b)/h for a,b in zip(v,f)])
    J=arb_mat(cols).transpose()
    V=J.inv()
    b=max(sum(abs(a) for a in r) for r in V.tolist())
    print('forward inverse norm',b.str(6))
    assert b<arb(10)**205
    return q,d


if __name__=='__main__':
    ctx.prec=6850
    for n in [6,8,10,12]:
        check(n)
