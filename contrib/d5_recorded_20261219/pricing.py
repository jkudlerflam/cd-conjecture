"""Rational price tests for larger reads. Units normalized by total source weight."""
from functools import lru_cache
from flint import fmpq as F
from transfer import profile,pair,x,transfer,positive,certified


@lru_cache(None)
def scalar(n,p,q,left):
    if n:
        Q,V=profile(n,p,q,left)
        return Q,[V[0]]
    d=x+4*q+(3*p if left else p)
    return d*d-p*p,[2*d]


def gain(n,m,p,q):
    L=scalar(n,p,q,True)
    R=scalar(m,p,q,False)
    if m>n:
        L,R=R,L
    M,d=pair(*L,*R)
    return F(M[0,0]*q,4*d)


def slope(n):
    return (gain(n+1,n+1,0,1)-gain(n-1,n-1,0,1))/2


def small(n,e,limit):
    q=2**e
    k=slope(n)
    ref=gain(n,n,1,q)
    minimum=(k/2-F(1,64*22**limit),-1,-1)
    for i in range(limit+1):
        for j in range(limit+1):
            if i==n and j==n:
                continue
            b=(ref+k*(i+j-2*n)/2-gain(i,j,1,q))/(abs(i-n)+abs(j-n))
            minimum=min(minimum,(b,i,j))
    b,i,j=minimum
    assert 2*b>F(360+3*n+1,q**4)
    print("grid",n,e,limit,i,j,"%.9g %.9g"%(float(k),float(b)))
    return ref,k


if __name__=="__main__":
    small(2,8,5)

    for n,e in [(2,8),(4,17),(6,26),(8,35),(10,45),(12,54)]:
        q=2**e
        T,_,ref=transfer(n,1,q)
        assert positive(T)==n
        assert ref==gain(n,n,1,q)
        k=slope(n)
        if n>=4:
            assert e>=2*n+9
        assert (F(40,n+6)+2)/q**4<k/2
        price=ref-(n+6)*k
        old=gain(n,n,0,1)-(n+6)*k
        print("n",n,"e",e,"price/S %.16g change/S %.6g"%(float(price),float(price-old)))

    for n in [14,16,18,20]:
        e=5*n-2
        assert e>=2*n+9
        T,a,ref=transfer(n,1,2**e)
        assert a>0 and certified(T)
        print("n",n,"e",e,"bits",T[0,0].bit_length(),"definite")
