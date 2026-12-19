"""Ground spin response on odd and even antiferromagnetic Ising rings."""
import numpy as np
from qubit import X,Y,Z,I,kron,measure,cells,bond


def term(q,g):
    d=1-g
    e=np.hypot(g-np.cos(q),np.sin(q))
    # k = pi has energy 2d. Only the modulus of the spinor overlap enters.
    overlap=(1+(np.cos(q)-g)/e)/2
    gap=8*g*np.sin(q/2)**2/(e+d)
    return overlap*((e+d)/gap)**2


def test(L,g=.5):
    q=2*np.pi/L
    h=bond((1.,0.,0.,0.,-g))
    A=.16*X-.23*Y+.94*Z
    c=cells(L,h)
    E,U=np.linalg.eigh(c.sum(axis=0))
    assert E[1]-E[0]>1.e-6
    parity=U[:,0].conj()@(kron(*([Z]*L))@U[:,0])
    assert abs(parity-1)<1.e-10
    vacuum=measure((E,U),c,1)
    single=term(q,g)/L if L%2 else 0.
    assert vacuum+1.e-10>=single
    def raw(B):
        return measure((E,U),cells(L,h+kron(B,I)-kron(I,B),raw=True),1)
    a=raw(0.*I)
    b=raw(A)
    d=raw(-A)
    assert b>=a and abs(d-b)<1.e-10
    print("L",L,"single %.9g full %.9g raw %.9g improved %.9g"%
          (single,vacuum,a,b))


if __name__=="__main__":
    for L in (4,5,6,7,8,9):
        test(L)
    for L in (101,1001,10001,100001,1000001):
        q=2*np.pi/L
        print("L",L,"scaled single %.11f"%(q**4*term(q,.5)))
