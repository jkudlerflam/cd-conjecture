"""Direct checks of the physical-spin square completion and logarithmic weight."""
from functools import reduce
import numpy as np

X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1.,-1.])
Y=1j*X@Z
I=np.eye(2)


def mesh(L,p):
    k=np.arange(1,L,2)*np.pi/L
    eps=4*np.sin(k)
    a=np.maximum(p,eps-8*p)
    return k,eps,a


def spins(L,p):
    k,eps,a=mesh(L,p)
    x=[]
    y=[]
    for j in range(L):
        for dest,P in ((x,X),(y,Y)):
            dest.append(reduce(np.kron,[Z]*j+[P]+[I]*(L-j-1)))
    A=[-1j*y[i]@y[i+1] for i in range(L-1)]+[1j*y[-1]@y[0]]
    B=[1j*x[i]@x[i+1] for i in range(L-1)]+[-1j*x[-1]@x[0]]
    def fourier(ops,q):
        return sum(np.exp(-1j*j*q)*op for j,op in enumerate(ops))
    c=[fourier(y,t)/np.sqrt(2*L) for t in k]
    cs=[t.conj().T for t in c]
    ns=[t@u for t,u in zip(cs,c)]
    E=sum(A)
    s=2/L*sum(np.sin(k))
    Id=np.eye(2**L)
    np.testing.assert_allclose(E+s*L*Id,sum(e*h for e,h in zip(eps,ns)),atol=1.e-12)
    V=sum((t+s*Id)@u for t,u in zip(A,B))
    normal,create,plus,raw,scalar=0,0,0,0,0
    for i,t in enumerate(k):
        b=0
        for j,u in enumerate(k):
            J=-2j*(np.exp(1j*u)-np.exp(-1j*t))*fourier(B,t-u)/L
            normal+=cs[i]@J@c[j]
            d=-2j*(np.exp(-1j*u)-np.exp(-1j*t))*fourier(B,t+u)/L
            b+=a[i]/(a[i]+a[j])*d@cs[j]
            if i<j:
                create+=d@cs[i]@cs[j]
                scalar+=d.conj().T@d/(a[i]+a[j])
        plus+=cs[i]@b
        raw+=b.conj().T@b/a[i]
    np.testing.assert_allclose(plus,create,atol=2.e-12)
    np.testing.assert_allclose(V,normal+plus+plus.conj().T,atol=2.e-12)
    N=sum(ns)
    assert min(np.linalg.eigvalsh(4*N+normal))>-2.e-11
    assert min(np.linalg.eigvalsh(4*N-normal))>-2.e-11
    err=(64/L)*sum(1/a)
    assert min(np.linalg.eigvalsh(scalar-raw+err*N))>-2.e-10
    # Exact unsimplified bound from the square before kinetic absorption.
    bottom=sum((e-h)*n for e,h,n in zip(eps,a,ns))-p*4*N-p*p*(scalar+err*N)
    for g in [p,-p]:
        test=E+s*L*Id+g*V-bottom
        assert min(np.linalg.eigvalsh(test))>-1.e-10
    print("L",L,"spin Fourier terms, pair identity and both signs OK")


def weight(L,p):
    k,eps,a=mesh(L,p)
    n=L//4
    return np.sum(8*np.cos(k[:n])**2/a[:n])/L


if __name__=="__main__":
    for L in (4,8):
        spins(L,1/200)
    print("D(pi,p/2)-D(pi,p) divided by log two")
    for j in (7,10,13,17):
        p=2.**-j
        L=32*2**j
        value=(weight(2*L,p/2)-weight(L,p))/np.log(2)
        print("p=2^-%d L=%d %.9f"%(j,L,value))
    print("limit %.9f"%(1/np.pi))
    assert abs(value-1/np.pi)<1.e-5
