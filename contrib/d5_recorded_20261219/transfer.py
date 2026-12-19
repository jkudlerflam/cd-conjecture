"""Exact terminal profiles and cross-pairing with integer polynomial arithmetic."""
from flint import fmpz_poly as P, fmpq_poly, fmpz_mat, fmpq

x=P([0,1])


def leg(n,offset,near,w,g):
    # All entries in integer units. Start at the far turn and append n edges.
    d=x+offset
    a=d
    D=d*d
    prev=P([1])
    v=[]
    A,B,C=w*w+g*g,w*w-g*g,2*w*g
    for j in range(1,n+1):
        d=x+4*max(w,g)+(near if j==n else 0)
        prev,D,a,v=(D,d*d*D-2*d*A*a+B*B*prev,d*D-A*a,[B*t for t in v]+[-C*a])
    return D,a,v


def profile(n,p,q,left):
    # g=p, w=q after interchange. Physical t=p/q.
    far,near=(p,2*p) if left else (p,0)
    D,a,v=leg(n,4*q+far+p,near,q,p)
    F,b,u=leg(n,4*q+far-p,near,q,p)
    cols=[r*F-s*D for r,s in zip(v,u)]
    if not left:
        cols.reverse()
    return D*F,[a*F+b*D]+cols


def pair(Q,V,S,W):
    # Entry (i,j) is [z^(d-1)] V_i W_j(-z)/S(-z) reduced modulo monic Q.
    d=Q.degree()
    common,c,_=fmpq_poly(S(-x)).xgcd(fmpq_poly(Q))
    assert common==1 and Q.leading_coefficient()==1
    num,den=c.numer(),c.denom()
    assert num*S(-x)%Q==den
    # Compute the linear functional once on 1,z,...,z^(2d-2).
    m=[]
    for i in range(2*d-1):
        m.append(num[d-1])
        num=(x*num)%Q
    L=fmpz_mat([[v[i] for i in range(d)] for v in V])
    R=fmpz_mat([[(-1)**i*w[i] for i in range(d)] for w in W])
    H=fmpz_mat([[m[i+j] for i in range(d)] for j in range(d)])
    return L*H*R.transpose(),den


def transfer(n,p,q):
    assert n>0 and 0<p<q
    Q,V=profile(n,p,q,True)
    S,W=profile(n,p,q,False)
    M,d=pair(Q,V,S,W)
    T=fmpz_mat([[M[i+1,j+1] for j in range(n)] for i in range(n)])
    a,b=(q*q+p*p)**2,4*p*p*q*q
    return T,fmpq(q*(a-b),4*d*(a+b)),fmpq(q*M[0,0],4*d)


def positive(T):
    """Sign of leading pivots by fraction-free symmetric elimination."""
    n=T.nrows()
    a=(T+T.transpose()).tolist()
    old=1
    for i in range(n):
        pivot=a[i][i]
        if pivot<=0:
            return i
        for j in range(i+1,n):
            for k in range(j,n):
                y=a[j][k]*pivot-a[i][k]*a[i][j]
                a[j][k]=y//old
        old=pivot
    return n

def certified(T,bits=1024):
    """Prove positivity after dyadic rounding and a worst-case row-sum allowance."""
    n=T.nrows()
    k=max(0,max(abs(x).bit_length() for x in T.entries())-bits)
    S=T+T.transpose()
    L=fmpz_mat([[(S[i,j]>>k)-n*int(i==j) for j in range(n)] for i in range(n)])
    return positive(L)==n


def check():
    from band import calc
    import numpy as np
    for n,p,q in [(2,1,250),(2,2,25),(3,2,25)]:
        T,a,_=transfer(n,p,q)
        Z=np.array([[float(a*x) for x in row] for row in T.tolist()])
        for strong in (False,True):
            ref,err=calc(n,p/q,strong)
            signs=(-1)**(n-1+np.add.outer(np.arange(n),np.arange(n))) if strong else 1
            assert np.max(abs(Z*signs-ref))<1.e-22 and err<1.e-14
        print("literal",n,p,q,"matched")


def table(nmax):
    print("n exponent matrix_bits definite")
    for n in range(2,nmax+1,2):
        e=8*n+12
        T,a,_=transfer(n,1,2**e)
        assert a>0 and certified(T)
        print(n,e,T[0,0].bit_length(),"yes",flush=True)
    print("n larger_read_exponent pivots smaller_read_exponent pivots")
    for n,e in [(2,8),(4,17),(6,26),(8,35),(10,45),(12,54)]:
        fail=positive(transfer(n,1,2**(e-1))[0])
        ok=positive(transfer(n,1,2**e)[0])
        assert fail<n and ok==n
        print(n,e-1,fail,e,ok,flush=True)


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--max-n",type=int,default=12)
    args=p.parse_args()
    check()
    table(args.max_n)
