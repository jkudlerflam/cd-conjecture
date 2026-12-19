"""Check the mandatory exterior coefficient of the opposite high source."""
import numpy as np
from fractions import Fraction
from functools import reduce
from itertools import product

I=np.eye(2)
X=I[::-1]
Z=np.diag([1,-1])
Y=1j*X@Z


def kron(*args):
    return reduce(np.kron,args)


def analytic(t,m):
    result=0
    for x,y in product((1,-1),repeat=2):
        a,b=1+t*x,1+t*y
        result+=x*y*(1/(2*m)+1/(2*m+4*a*b/(a+b)))/4
    return result


def test(t,m,theta,q):
    def S(x):
        return np.cos(x)*X+np.sin(x)*Y
    V=np.eye(4)[:,[0,3]]
    Q=np.diag(np.exp(-.5j*q*np.array([1,-1])))
    R=kron(Q,I)@V
    A=R@(I+t*X)@R.conj().T
    B=m*(np.eye(4)+kron(X,S(theta+q)))/2
    cols=np.array([[1,0],[0,1],[0,np.exp(-1j*(theta+q))],
                   [np.exp(1j*(theta+q)),0]])/np.sqrt(2)
    assert np.allclose(B@cols,m*cols)
    H=kron(A,I,I)+kron(I,B,I)+kron(I,I,A)
    T=kron(I,cols,I)
    W=(T.conj().T@np.linalg.solve(H,T)).reshape([2]*6)
    coeff=np.einsum('abcijk,ia,kc->bj',W,S(q),S(-theta))/4
    error=np.max(abs(coeff-analytic(t,m)*I))
    assert error<1.e-12
    return error


if __name__=="__main__":
    a=analytic(Fraction(1,2),Fraction(1))
    assert a==Fraction(-1,105)
    print("high inverse coefficient",a)
    err=[test(t,m,theta,q) for t,m,theta,q in product(
        (-.7,0.,.25,.5,.85),(.2,1.,3.),(0.,np.pi/4,np.pi/2,.34),(0.,np.pi/4))]
    print(len(err),"complete matrix checks, errors below 1e-12")
