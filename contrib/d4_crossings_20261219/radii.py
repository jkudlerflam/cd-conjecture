"""Uniform relative boxes by Cauchy estimates and rigorous forward differences."""
from itertools import product
from math import prod,comb,factorial
from flint import arb,arb_mat,acb_mat,fmpq,ctx
from cross import path,intervals,transfer,signs

CASES={
    4: ((33,32,-23,48,-13),56,4,[0,1,10]),
    6: ((-20000000000,7826249168,-5599655222,-7981167038,11302450210),
        23500000000,660000000,[0,fmpq(1,2),fmpq(33,20),100]),
    8: ((1526091999276625754690,431261877792355850096,-695611909834955363208,
         938420462749198644924,347022230954371541878,5544656555893564057),
        2460000000000000000000,29180000000000000000,[0,fmpq(2,5),1,fmpq(5,2),20])
}


def multi(d,k):
    if d==1:
        yield (k,)
    else:
        for i in range(k+1):
            for a in multi(d-1,k-i):
                yield (i,)+a


def stencil(a):
    return [(tuple(b),prod((-1)**(i-j)*comb(i,j) for i,j in zip(a,b)))
            for b in product(*(range(i+1) for i in a))]


def bounds(n,spec=None):
    data,mu,s,points=CASES[n] if spec is None else spec
    h=data[:4]
    ref=max(map(abs,h))
    m=data[4]
    field=data[5] if len(data)>5 else 0
    D,A,V=path(n,h,m,field,True)[0]
    vals=intervals(D)
    assert vals[1]-vals[0]>arb(ref)/10
    assert arb(sum(x*x for x in h)).sqrt()*2+abs(m)+n*abs(field)<6*ref
    # Gap and strict spacing persist, allowing even a change in price.
    eps=fmpq(2,10**5) if n==4 else fmpq(1,10**6)
    assert mu*(1+eps)+vals[0]+arb(6*ref)*eps<-s*(n+4)
    k=0
    while abs(m)+arb(sum(x*x for x in h)).sqrt()*2+abs(field)*k+arb(eps)*(6*ref+abs(field)*k+mu)>=mu+s*(k+4):
        if k!=n:
            y=-mu-s*(k+4)+eps*(6*ref+abs(field)*k+mu)
            assert all(D>0 and a<0 for D,a,V in path(k,h,m,field,z=y)),k
        k+=1
    assert (1+eps)*abs(field)<s
    u=(A(vals[0])+V[0](vals[0]))/D.derivative()(vals[0])
    assert u>arb(1)/200


def sample(n,a,N):
    coeffs,mu,s,points=CASES[n]
    base=max(map(abs,coeffs[:4]))
    y=[2*v*(N+i) for i,v in zip(a,coeffs)]
    h=y[:4]
    m=y[4]
    field=y[5] if len(y)>5 else 0
    B,z=transfer(n,h,m,field)
    D,A,V=path(n,h,m,field,True)[0]
    q=(A(z)+V[0](z))/D.derivative()(z)
    B=B*(q*q*(2*N*base))
    S=(B+B.transpose())/2
    K=(B-B.transpose())/2
    dets=[]
    for point in points:
        x=arb(point)
        z=(acb_mat(S*x)+acb_mat(K)*1j).det()
        assert z.imag.contains(0)
        dets.append(z.real/((x+1)**n))
    return B,dets


def sample_all(n,p,N):
    d=len(CASES[n][0])
    values={}
    bounds(n)
    for k in range(p+1):
        for a in multi(d,k):
            values[a]=sample(n,a,N)
    return values


def tail(U,r,R,p):
    x=arb(r)/R
    assert x<1
    return U*x**(p+1)/(1-x)


def errors(n,p,N,tab,*,points=None,ceiling=100):
    d=len(next(iter(tab)))
    if points is None:
        points=CASES[n][3]
    B,base=tab[(0,)*d]
    L=[max(abs(x).upper() for x in B.entries())]
    H=[[a] for a in base]
    delta=arb(1)/N
    def err(k,r,M):
        return 2**k*tail(M,k*delta,r,k)*N**k
    e=[arb(0)]
    for k in range(1,p+1):
        P=[arb(0) for _ in range(n*n)]
        for line in H:
            line.append(arb(0))
        norm=arb(0)
        for a in multi(d,k):
            weights=stencil(a)
            fac=prod(factorial(j) for j in a)
            Z=arb_mat(n,n)
            f=[arb(0) for _ in H]
            for b,v in weights:
                M,det=tab[b]
                Z+=M*v
                for j in range(len(H)):
                    f[j]+=det[j]*v
            norm+=arb(1)/fac
            for j,z in enumerate(Z.entries()):
                P[j]+=abs(z)*N**k/fac
            for j,z in enumerate(f):
                H[j][k]+=abs(z)*N**k/fac
        e.append(norm)
        L.append(max(z.upper() for z in P)+norm*err(k,arb(1)/1000,ceiling))
    weights=[]
    S=(B+B.transpose())/2
    K=(B-B.transpose())/2
    for pt in points:
        x=arb(pt)
        M=(acb_mat(S*x)+acb_mat(K)*1j)/(1+x)
        g=(M*M).charpoly()
        weights.append([factorial(j)*comb(n,j)*abs(g[j].real).sqrt()
                        for j in range(n+1)])

    def margins(R,r):
        # A second Cauchy disk. Bound all minors of the center by Cauchy-Binet.
        sup=sum(L[k]*R**k for k in range(1,p+1))+tail(ceiling,R,arb(1)/1000,p)
        res=[]
        for j,v in enumerate(base):
            M=sum(a*sup**k for k,a in enumerate(weights[j]))
            dt=tail(M,r,R,p)
            dif=sum(e[k]*err(k,R,M)*r**k for k in range(1,p+1))
            res.append((dt+dif+sum(H[j][k]*r**k for k in range(1,p+1)))/abs(v))
        return res
    return L,H,margins

def counter(n,r,signvec):
    y,mu,s,pts=CASES[n]
    assert len(y)==len(signvec) and all(abs(j)==1 for j in signvec)
    den=int(r.denominator)
    x=[2*u*(den+d*int(r.numerator)) for u,d in zip(y,signvec)]
    B,z=transfer(n,x[:4],x[4],x[5] if len(x)>5 else 0)
    m=n//2
    # Fit det(t S+i A)/|det B| at t=0,1,...,m as a polynomial of t^2.
    G=arb_mat([[i**(2*j) for j in range(m+1)] for i in range(m+1)])
    raw=signs(B,list(range(m+1)))
    c=G.solve(arb_mat([[q/abs(B.det())] for q in raw])).entries()
    assert not c[-1].contains(0) and not c[0].contains(0)
    # Sylvester resultant of polynomial and derivative.
    a=c[::-1]
    b=[(m-j)*a[j] for j in range(m)]
    rows=[[0]*i+a+[0]*(m-2-i) for i in range(m-1)]
    rows+=[[0]*i+b+[0]*(m-1-i) for i in range(m)]
    discr=arb_mat(rows).det()*((-1)**(m*(m-1)//2))/a[0]
    if n==4:
        assert discr>0 and c[-1]*c[0]<0
    else:
        assert discr<0
        # One conjugate pair, and exactly m-2 positive real roots.
        if n==6:
            assert raw[0]*raw[1]<0
        else:
            middle=signs(B,[0,fmpq(1,2),1,2,3])[1]
            assert middle*raw[0]<0 and raw[0]*raw[1]>0
    print("counter",r,tuple(signvec),"discriminant %.6g"%float(discr),
          "positive roots in t^2",1 if n==4 else m-2)


def certify(n,p,k,lo,hi,signvec):
    N=10**38
    a=fmpq(2,10**5) if n==4 else fmpq(1,10**6)
    assert 0<lo<hi<=a
    tab=sample_all(n,p,N)
    L,H,f=errors(n,p,N,tab)
    R=arb(10)**(-arb(k)/4)
    assert 0<arb(lo)<R and R<arb(1)/1000 and arb(p)/N<R
    v=f(R,arb(lo))
    assert all(x<1 for x in v)
    base=tab[(0,)*len(signvec)][1]
    assert all(x*y<0 for x,y in zip(base,base[1:]))
    print("n",n,"samples",len(tab),"radius",lo,"relative bounds",
          " ".join("%.6g"%float(x) for x in v),flush=True)
    counter(n,hi,signvec)


if __name__=="__main__":
    ctx.prec=2700
    certify(4,9,18,fmpq(9,10**6),fmpq(103,10**7),(-1,-1,1,1,1))
    certify(6,4,24,fmpq(2,10**12),fmpq(21,10**13),(1,-1,1,-1,1))
    certify(8,3,27,fmpq(2,10**21),fmpq(212,10**23),(-1,-1,1,1,-1,-1))
