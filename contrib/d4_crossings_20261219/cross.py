"""Ball arithmetic for real asymmetric four-state walks with optional group field."""
from flint import arb,arb_mat,acb_mat,ctx,fmpz_poly,fmpq
from math import isqrt

x=fmpz_poly([0,1])


def path(n,h,m,field=0,back=False,z=x,*,fee=0):
    """Terminal polynomials in increasing site order, or evaluations at real z.

    A positive fee charges species zero at either end of a nonempty
    tape and 99/65 times as much once on the empty tape.
    """
    if fee:
        assert fee>0 and fee%2==0 and (n or fee%130==0)
    u,v,w,r=h
    det=u*r-v*w
    if back:
        v,w=w,v
    rows=[]
    for j in range(n+1):
        k=n-j if back else j
        y=z-field*(2*k-n)
        half = (fee//2 if n else 99*fee//130) if j in (0,n) else 0
        y, mass = y-half, m+half
        if not j:
            prev,D,a,b,V=1,y*y-mass*mass,y,mass+z*0,[]
        else:
            p=u*u*(a+b)+v*v*(a-b)
            q=w*w*(a+b)+r*r*(a-b)
            Q=(p-q)
            P=(p+q)
            if isinstance(z,fmpz_poly):
                P=P//2
                Q=Q//2
                assert P*2==p+q and Q*2==p-q
            else:
                P=P/2
                Q=Q/2
            s=u*w*(a+b)+v*r*(a-b)
            a,b=y*D-P,mass*D+Q
            V=[t*det for t in V]+[s]
            prev,D=D,(y*y-mass*mass)*D-2*(y*P+mass*Q)+det*det*prev
        rows.append((D,a,[b]+(V[::-1] if back else V)))
    return rows[::-1] if back else rows


def intervals(p):
    roots=[]
    for t,n in p.complex_roots():
        assert n==1 and t.imag.contains(0)
        # Only use the approximations as hints. Certify by real signs.
        a=t.real.mid()
        guard=max(arb(1),abs(a))*(arb(2)**(-ctx.prec//2))
        w=arb(a,guard)
        assert p(w.lower())*p(w.upper())<0
        roots.append(w)
    roots.sort(key=float)
    assert len(roots)==p.degree()
    assert all(a<b for a,b in zip(roots,roots[1:]))
    return roots


def eye(d):
    return arb_mat([[int(i==j) for i in range(d)] for j in range(d)])


def col(v):
    return arb_mat([[q] for q in v])


def turn(T,a,v,*,sizes=None):
    """Transport the spin frame through a scalar plus vector."""
    u=col([T[i,0] for i in range(T.nrows())])
    v=col(v)
    s=(u.transpose()*v)[0,0]
    w=v-u*s
    r=(w.transpose()*w)[0,0]
    p=a+s
    D=r+p*p
    assert D>0
    if sizes is not None:
        sizes.append(D)
    W=(w*u.transpose()-u*w.transpose())*p-w*w.transpose()-(u*u.transpose())*r
    return T+(W*T)*(2/D)


def frame(n,h,z,rev,u,*,history=None):
    N=n+1
    W=turn(eye(N),arb(1),u)
    T=W
    sizes=[] if history is not None else None
    rel=arb(1)
    if history is not None:
        history.append((rel,T))
    a,b,c,d=h
    p,q=a+d,c-b
    if p==q==0:
        p=1
    r=p*p+q*q
    ct,st=arb(p*p-q*q)/r,arb(2*p*q)/r
    # Up to a scalar, h is the rotation (p,q) times this symmetric matrix.
    j,l,k=a*p+c*q,b*p+d*q,d*p-b*q
    assert l==c*p-a*q
    for i in range(1,N):
        V=[0]*N
        V[0],V[i]=j-k,2*l
        T=turn(T,j+k,V,sizes=sizes)
        R=eye(N)
        R[0,0],R[i,i]=ct,ct
        R[0,i],R[i,0]=-st,st
        T=R*T
        D,A,V=rev[i]
        assert not D(z).contains(0)
        T=turn(T,A(z),[V[0](z)]+[0]*i+[p(z) for p in V[1:]],sizes=sizes)
        if history is not None:
            rel=rel*sizes[-2]*sizes[-1]/(4*r*D(z)**2)
            history.append((rel,T))
    return W,T


def transfer(n,h,m,field=0,*,wall_gap=1,wall_weight=0):
    assert h[0]*h[3]!=h[1]*h[2]
    rows=path(n,h,m,field)
    rev=path(n,h,m,field,True)
    D=rows[-1][0]
    assert D==rev[0][0] and D.degree()==2*n+2
    energies=intervals(D)
    z=energies[0]
    dD=D.derivative()
    def boundary(row):
        D,A,V=row
        w=2*A(z)/dD(z)
        assert w>0
        u=[p(z)/A(z) for p in V]
        assert 1+u[0]>0
        profiles=arb_mat([[p(y)/dD(y) for y in energies[1:]] for p in V])
        return w,u,profiles
    a,u,P=boundary(rev[0])
    b,v,Q=boundary(rows[-1])
    W,T=frame(n,h,z,rev,u)
    assert all((T[i,0]-v[i]).contains(0) for i in range(n+1))
    def restrict(U):
        return arb_mat([[U[i,j] for i in range(n+1)] for j in range(1,n+1)])
    L=(restrict(W)*P)*a
    R=(restrict(T)*Q)*b
    def kernel(gap):
        return 1/gap+wall_weight/(gap+wall_gap)
    heat=arb_mat([[kernel(y+w-2*z) for y in energies[1:]] for w in energies[1:]])
    return R*heat*L.transpose(),z


def signs(B,points):
    n=B.nrows()
    A=(B-B.transpose())/2
    S=(B+B.transpose())/2
    assert len(points)==n//2+1 and all(l<r for l,r in zip(points,points[1:]))
    assert points[0]>=0
    out=[]
    for x0 in points:
        # Hermitian real-momentum pencil x S+i A.
        r=arb(x0)
        M=acb_mat(S*r)+acb_mat(A)*1j
        p=M.det()
        assert p.imag.contains(0)
        out.append(p.real)
    return out


def spacing(n,h,m,mu,slope,z,field=0,*,fee=0):
    slope=fmpq(slope)
    k=0
    bound=isqrt(4*sum(t*t for t in h))+1+abs(m)
    assert slope>abs(field) and z+mu<-arb(slope)*(n+4)
    while bound+k*abs(field)>=mu+slope*(k+4):
        if k!=n:
            y=-mu-slope*(k+4)
            rows=path(k,h,m,field,z=y,fee=fee)
            assert all(D>0 and a<0 for D,a,V in rows),k
        k+=1
    return k

def check(n,h,m,mu,slope,points,field=0):
    assert n>0 and n%2==0
    B,z=transfer(n,h,m,field)
    tail=spacing(n,h,m,mu,slope,z,field)
    sig=signs(B,points)
    assert all(x0*x1<0 for x0,x1 in zip(sig,sig[1:]))
    print("n",n,"walk",h,"mass",m,"price",mu,"slope",slope,"group field",field)
    print("energy %.15g tail %d"%(float(z),tail))
    print("tan-grid"," ".join(map(str,points)))
    print("det"," ".join("%.10g"%float(t) for t in sig))
    print("certified leading c",n//2)
    return B


if __name__=="__main__":
    ctx.prec=640
    check(4,(33,32,-23,48),-13,56,4,[0,1,10])
    check(6,(-20000000000,7826249168,-5599655222,-7981167038),
          11302450210,23500000000,660000000,[0,fmpq(1,2),2,100])
    Q=2*10**21
    check(8,(1526091999276625754690,431261877792355850096,
             -695611909834955363208,938420462749198644924),
          347022230954371541878,123*Q//100,1459*Q//100000,
          [0,fmpq(2,5),1,fmpq(5,2),20],5544656555893564057)
