"""Integer minors for the exact tied hop. Only standard library arithmetic."""
from math import gcd
from rank import table


def det(rows):
    a=[list(r) for r in rows]
    prev=sign=1
    for i in range(len(a)-1):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:
            return 0
        a[i],a[j]=a[j],a[i]
        if i!=j:
            sign=-sign
        for j in range(i+1,len(a)):
            for l in range(i+1,len(a)):
                x=a[i][i]*a[j][l]-a[j][i]*a[i][l]
                assert x%prev==0
                a[j][l]=x//prev
        prev=a[i][i]
    return sign*a[-1][-1]


def integer(A):
    B=[]
    for j,row in enumerate(A,3):
        b=[]
        for i,a in enumerate(row,1):
            x=a*2**(4*j+8*i+6)*4/81
            # d/z1 squared times d/z2 squared = 81/4.
            assert x.denominator==1 and 0<x<=2**(5*(4*j+8*i+6)+4)
            b.append(x.numerator)
        B.append(b)
    return B


def lower(B,n):
    b=(n+2)**2//gcd(4,(n+2)**2)
    r=1  # Strict positivity of every mixed difference.
    for k in range(1,min(len(B[0]),n-2)+1):
        for j in range(min(n-1,len(B))-k+1):
            d=det([row[:k] for row in B[j:j+k]])
            t=k
            while t>r and d%b==0:
                d//=b
                t-=1
            r=max(r,t)
    return r


if __name__=="__main__":
    B=integer(table(39,8,True))
    for n in range(4,21):
        print(n,"bits, exact tied rank at least",lower(B,n))
