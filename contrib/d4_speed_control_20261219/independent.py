"""Reductions of the ground path and split reciprocal pencil."""
from flint import nmod as R,nmod_poly as P,nmod_mat as M
from math import isqrt
from pathlib import Path
import json

from split import WITNESS, WALL, denominator

def load(n,p,filename="examples.json",wall=WALL):
    data=json.loads(Path(__file__).with_name(filename).read_text())[str(n)]
    if not data[0]%p: raise ZeroDivisionError
    x=[R(j,p)/abs(data[0]) for j in data]
    w=wall[n]
    return x+[R(int(w.numerator),p)/int(w.denominator)]

def paths(n,x,p,back=False):
    """Same prefix or suffix determinants as verify.path, in the residue field."""
    u,v,w,r,m,F=x[:6]
    if back: v,w=w,v
    L=u*r-v*w
    X=P([0,1],p)
    rows=[]
    for j in range(n+1):
        y=X-F*(n-2*j if back else 2*j-n)
        if j==0:
            pre,D,a,b,V=P([1],p),y*y-m*m,y,P([m],p),[]
        else:
            A=(a+b)*(u*u)+(a-b)*(v*v)
            B=(a+b)*(w*w)+(a-b)*(r*r)
            c=(A+B)*(R(1,p)/2)
            d=(A-B)*(R(1,p)/2)
            t=(a+b)*(u*w)+(a-b)*(v*r)
            V=[z*L for z in V]+[t]
            a,b=y*D-c,D*m+d
            pre,D=D,(y*y-m*m)*D-(y*c+d*m)*2+pre*(L*L)
        rows.append((D,a,[b]+(V[::-1] if back else V)))
    return rows[::-1] if back else rows
def eye(n,p):return M([[int(i==j) for j in range(n)] for i in range(n)],p)
def col(x,p):return M([[a] for a in x],p)
def matrows(A,rows,cols,p):return M([[A[i,j] for j in cols] for i in rows],p)
def turn(T,a,v,p):
    # On the current positive sign space the scalar-plus-vector product
    # is a scalar plus a simple bivector. Use its rotation on real axes.
    u=col([T[i,0] for i in range(T.nrows())],p)
    v=col(v,p)
    s=(u.transpose()*v)[0,0]
    w=v-u*s
    r=(w.transpose()*w)[0,0]
    h=a+s
    d=r+h*h
    W=(w*u.transpose()-u*w.transpose())*h-w*w.transpose()-(u*u.transpose())*r
    return T+(W*T)*(2/d),d

def calc(n,x,p,E):
    """Return both matrices in (4) at a simple path root modulo p."""
    N=n+1
    rows=paths(n,x,p)
    rev=paths(n,x,p,True)
    D=rows[-1][0]
    assert D(E)==0 and D==rev[0][0]
    dp=D.derivative()(E)
    L,A,V=rev[0]
    u=[v(E)/A(E) for v in V]
    W=turn(eye(N,p),1,u,p)[0]
    T=W
    rho=2*A(E)/dp
    hist=[(rho,T)]
    a,b,c,d=x[:4]
    j,q=a+d,c-b
    r=j*j+q*q
    ct,st=(j*j-q*q)/r,(2*j*q)/r
    h,l,k=a*j+c*q,b*j+d*q,d*j-b*q
    assert l==c*j-a*q
    for i in range(1,N):
        V=[0]*N
        V[0],V[i]=h-k,2*l
        T,w=turn(T,h+k,V,p)
        Q=eye(N,p)
        Q[0,0],Q[i,i],Q[0,i],Q[i,0]=ct,ct,-st,st
        T=Q*T
        K,A,V=rev[i]
        T,f=turn(T,A(E),[V[0](E)]+[0]*i+[v(E) for v in V[1:]],p)
        rho=rho*w*f/(4*r*K(E)**2)
        hist.append((rho,T))
    assert sum(z for z,T0 in hist)==1
    assert T.transpose()*T==eye(N,p)
    assert all(T[i,0]==V(E)/rows[-1][1](E) for i,V in enumerate(rows[-1][2]))
    ix=range(1,N)
    def channel(g):
        b=g/2
        def qt(F):
            return F(P([E-b,1],p))//P([-b,1],p)
        q=qt(D)
        l=2*n+1
        H=M(l,l,p)
        for i in reversed(range(l)):
            for j in range(i%2,l,2):
                H[i,j]=-2*q[i+1]*q[j]
                if i+1<l and j:H[i,j]-=H[i+1,j-1]
        assert H==H.transpose()
        def project(row,T):
            _,A,V=row
            R=matrows(T,range(N),ix,p).transpose()*(2*A(E)/dp)
            t=[qt(v) for v in V]
            return R*M([[v[i] for i in range(l)] for v in t],p)
        L=project(rev[0],W)
        G=project(rows[-1],T)
        return G*H.solve(L.transpose())
    B=channel(R(0,p))
    if x[7]!=0:B+=channel(x[6])*x[7]
    C=M(n,n,p)
    for j,(rho,U) in enumerate(hist):
        K=M(n,n,p)
        for i in range(1,n):
            if j!=i:
                K[i-1,i]=rho
                K[i,i-1]=-rho
        U=matrows(U,ix,ix,p)
        C+=U.transpose()*K*U
    assert C.transpose()==-C
    return B,C

def planar(B,A,p):
    """Interpolate the determinant as a polynomial of z+1/z."""
    n=B.nrows()
    pts=[R(j,p) for j in range(2,n+3)]
    V=M([[(j+1/j)**i for i in range(n+1)] for j in pts],p)
    ys=col([(B*j-B.transpose()*(1/j)+A).det() for j in pts],p)
    w=V.solve(ys)
    F=P([w[i,0] for i in range(n+1)],p)
    assert F[n]==B.det()
    return F
def prime(p):
    return p > 2 and all(p%j for j in range(2, isqrt(p)+1))


def run(n, read=load, places=WITNESS, denom=denominator):
    q, *witnesses = places[n]
    assert prime(q)
    D = paths(n, read(n, q), q)[-1][0]
    assert D.degree() == 2*n+2 and D[2*n+2] == 1
    factors = D.factor()[1]
    assert len(factors) == 1 and factors[0][1] == 1
    print("n", n, "irreducible path mod", q, "degree", D.degree())
    for i, (p, root) in enumerate(witnesses):
        assert prime(p)
        x = read(n, p)
        E = R(root, p)
        D = paths(n, x, p)[-1][0]
        assert D(E) == 0 and D.derivative()(E) != 0
        B, A = calc(n, x, p, E)
        t = 1/R(denom(n), p)
        assert t == 1
        F = planar(B, A*t, p)
        assert F.degree() == n and F(2)*F(-2) != 0
        factors = F.factor()[1]
        assert all(k == 1 for _, k in factors)
        degrees = sorted(f.degree() for f, _ in factors)
        print("   prime", p, "root", root, "degrees", degrees)
        if i == 0:
            assert degrees == [n]
        elif i == 1:
            assert degrees == [1, n-1]
        else:
            f, = [a for a, _ in factors if a.degree()%2 == 0]
            test = f(2)*f(-2)
            assert f.degree() == 2 and test**((p-1)//2) == p-1
            print("   quadratic", f, "nonsquare norm", test)


if __name__ == '__main__':
    for n in WITNESS:
        run(n)
