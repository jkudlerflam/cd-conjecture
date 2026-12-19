"""Integer interval certificate of a two-mode band on four physical letters."""
from fractions import Fraction as F
import numpy as np

scale=10**42


class Iv:
    """Closed interval in integer multiples of 1/scale."""
    def __init__(self,a,b=None):
        if b is None:
            self.a=self.b=int(a)*scale
            assert int(a)==a
        else:
            self.a,self.b=int(a),int(b)
            assert self.a<=self.b and self.a==a and self.b==b

    @staticmethod
    def wrap(x):
        return x if isinstance(x,Iv) else Iv(x)

    def __add__(self,o):
        z=Iv.wrap(o)
        return Iv(self.a+z.a,self.b+z.b)

    __radd__=__add__

    def __neg__(self):
        return Iv(-self.b,-self.a)

    def __sub__(self,o):
        return self+(-Iv.wrap(o))

    def __rsub__(self,o):
        return o+(-self)

    def __mul__(self,o):
        z=Iv.wrap(o)
        c=[x*y for x in (self.a,self.b) for y in (z.a,z.b)]
        return Iv(min(c)//scale,-((-max(c))//scale))

    __rmul__=__mul__

    def __truediv__(self,o):
        z=Iv.wrap(o)
        assert z.a*z.b>0
        c=[(x*scale,y) for x in (self.a,self.b) for y in (z.a,z.b)]
        return Iv(min(x//y for x,y in c),max(-((-x)//y) for x,y in c))

    def between(self,left,right):
        return F(left)*scale<self.a<=self.b<F(right)*scale

    def __repr__(self):
        return "%.12g (width %d units)"%((self.a+self.b)/(2*scale),self.b-self.a)


def positive(k,y):
    # Strict Schur test for K_k-yI. r,t are the diagonal entries in species.
    r,t,q=F(-5)-y,F(5)-y,F(0)
    for j in range(k+1):
        D=r*t-q
        if not (r>0 and D>0):
            return False
        a,b=t/D,r/D
        r,t=-5-y-4*a-16*b,5-y-36*a-36*b
        q=q*(36/D)**2+(12*a-24*b)**2
    return True


def poly(x):
    return x**6-259*x**4-640*x**3+13587*x*x+32640*x-89425


def roots():
    ans=[]
    for k in (-11,-10,-5,1,7,15):
        a,b=k*scale,(k+1)*scale
        first=poly(k)
        assert first*poly(k+1)<0
        while a+1<b:
            mid=(a+b)//2
            y=poly(F(mid,scale))
            assert y
            if first*y<0:
                b=mid
            else:
                a=mid
        ans.append(Iv(a,b))
    return ans


def matrix():
    # One copy of Cl_2 on the data. All integer matrix computations use Python ints.
    X=np.array([[0,1],[1,0]],object)
    Z=np.diag(np.array([1,-1],object))
    H=np.diag(np.array(([-5]*2+[5]*2)*3,object))
    I=np.eye(2,dtype=object)
    for j,A in enumerate((X,Z)):
        T=np.block([[2*I,4*A],[-6*A,6*I]])
        a,b=slice(4*j,4*j+4),slice(4*j+4,4*j+8)
        H[b,a]=T
        H[a,b]=T.T
    J=np.block([[0*I,-I],[I,0*I]])  # Y_c/i
    return H,J


def certify():
    r=roots()
    print("ground",r[0])
    assert r[0].between("-10.542","-10.541")
    for k in range(12):
        if k!=2:
            assert positive(k,-2-F(71,50)*(k+4))
    assert F(48,5)**2>92 and 5+2*F(48,5)<2+F(71,50)*16
    print("spacing at 0..11 except 2 passed")
    H,J=matrix()
    I=np.eye(12,dtype=object)
    H2=H@H
    assert np.all(H2@H2@H2-259*H2@H2-640*H2@H+13587*H2+32640*H-89425*I==0)
    P=[]
    for i,x in enumerate(r):
        A=I
        for j,y in enumerate(r):
            if j!=i:
                A=(A@(H-I*y))/(x-y)
        assert np.trace(A).between("1.99","2.01")
        P.append(A)
    q=P[0][0,0]
    assert q.a>0
    print("terminal weight",q)
    profiles=[]
    for k in (0,8):
        s=slice(k,k+4)
        V=P[0][s,:2]
        rows=[]
        for A in P[1:]:
            C=(V.T@A[s,s]@J@V)/q
            # Coefficients of the real Pauli X,Z.
            rows.append([(C[0,1]+C[1,0])/2,(C[0,0]-C[1,1])/2])
        profiles.append(np.array(rows,dtype=object))
    G=np.array([[Iv(1)/(x+y-r[0]*2) for x in r[1:]] for y in r[1:]],object)
    B=profiles[1].T@G@profiles[0]
    print("transfer")
    print(B)
    s=(B[0,1]+B[1,0])/2
    a=(B[0,1]-B[1,0])/2
    det=B[0,0]*B[1,1]-s*s
    print("det S",det,"skew squared",a*a)
    assert B[0,0].a>0
    assert det.between("5.83e-10","5.85e-10")
    assert (a*a).between("1.93e-10","1.94e-10")


if __name__=="__main__":
    certify()
