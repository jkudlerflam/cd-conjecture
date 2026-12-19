"""Four-state dual walls. Test primaries, shifted returns and the local high inverse."""
from itertools import product
from fractions import Fraction as F
import numpy as np

I=np.eye(2)
X=I[::-1]
Z=np.diag([1.,-1.])
h=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
p=np.eye(4)[:,[1,2]]
q=np.kron(h,h)@p
r=np.kron(h[:,0],h[:,0]).reshape(4,1)
chi=p@np.array([[3],[4j]])/5


def both(*ops):
    a=np.ones((1,1))
    for b in ops:
        a=np.kron(a,b)
    return a


def D(n,i,A):
    return (np.eye(1<<n)+both(*([I]*i+[A,A]+[I]*(n-i-2))))/2


def contacts(a,b):
    # Outside pairs are either walls or ordinary unconstrained data.
    left=q if a else np.eye(4)
    right=q if b else np.eye(4)
    v=both(left,r@chi.T.conj()@p,right)
    charge=D(6,1,Z)+D(6,2,X)+D(6,3,Z)
    if a:
        charge+=D(6,0,X)
    if b:
        charge+=D(6,4,X)
    shift=v.T.conj()@np.linalg.solve(charge,v)
    predicted=both(np.eye(left.shape[1]),p.T@chi@chi.T.conj()@p,np.eye(right.shape[1]))
    return np.max(abs(shift-float(inverse(a,b))*predicted))


def inverse(a,b):
    m=[[F(0) for j in range(5)] for i in range(4)]
    m[0][4]=F(1)
    for i in range(4):
        m[i][i]=F(1+(i in (0,3))+a*(i&1)+b*(i>>1))
        m[i][i^1]=m[i][i^2]=F(1,2)
    for i in range(4):
        m[i]=[x/m[i][i] for x in m[i]]
        for j in range(4):
            if j!=i:
                m[j]=[x-m[j][i]*y for x,y in zip(m[j],m[i])]
    return m[0][4]


def regular(x):
    return not any(x[i-1]==x[(i+1)%len(x)]!=c for i,c in enumerate(x))


def swap(x,i):
    y=list(x)
    y[i],y[i-1]=y[i-1],y[i]
    return tuple(y)


def scan(n):
    count=0
    for x in product((0,1),repeat=n):
        if not regular(x):
            continue
        for i,c in enumerate(x):
            if c==0 or x[i-1]!=0:
                continue
            count+=1
            y=swap(x,i)
            assert not regular(y)
            erases=[j for j,d in enumerate(y) if d==0 and y[j-1]==1
                    and regular(swap(y,j))]
            assert erases==[i]
    return count


if __name__=="__main__":
    for a,b in product((0,1),repeat=2):
        err=contacts(a,b)
        print(a,b,inverse(a,b),F(3,4)-inverse(a,b),"%.1e"%err)
        assert err<1.e-12
    print("length marked_sources")
    for n in range(6,17):
        print(n,scan(n))
