"""Two independent endpoint axes from a single high row."""
import numpy as np
from scipy.optimize import brentq
from reader import X,Y,I,C,rot,bond


def setup(h,k):
    # f,e order, carrier basis sets both the anti-release and the pricing.
    L=rot(h*X-2*Y)[::-1,::-1]
    R=rot(X+k*Y)[::-1,::-1]
    l,r=L[0,0].real,R[0,0].real
    def poly(t):
        p=t+2*l
        s=t-2*r
        return t*p*s-abs(L[0,1])**2*s-abs(R[0,1])**2*p
    base=max(0.,-2*l,2*r)
    hi=base+1.
    while poly(hi)<0.:
        hi*=2.
    t=brentq(poly,np.nextafter(base,hi),hi)
    p=np.sqrt(t+2*l)
    s=np.sqrt(t-2*r)
    q=L[1,0]/p
    z=R[0,1]/s
    assert abs(t-abs(q)**2-abs(z)**2)<1.e-9
    a={"0f":p,"0e":q,"f0":z,"e0":s}
    return a,t,t+l,t-r


def test(h,k):
    a,t,b,c=setup(h,k)
    p,q,z,s=(a[j] for j in ("0f","0e","f0","e0"))
    left=np.array([[abs(p)**2,p*q.conjugate()],[q*p,abs(q)**2+abs(z)**2]])
    right=np.array([[abs(q)**2+abs(z)**2,z*s],[s*z.conjugate(),abs(s)**2]])
    assert np.allclose(2*rot(Y)+left[::-1,::-1],b*I+h*rot(X))
    assert np.allclose(-rot(X)+right[::-1,::-1],c*I+k*rot(Y))
    _,H=bond(101,37,7,a=a)
    print(h,k,f"{t:.9f} {b:.9f} {c:.9f}",np.count_nonzero(np.triu(abs(H)>1e-10,1)))


if __name__=="__main__":
    print("h k shared_cost left_scalar right_scalar reversible_pairs")
    for h,k in [(0,0),(.5,-.25),(1,1),(-2,3),(3,-4)]:
        test(h,k)
