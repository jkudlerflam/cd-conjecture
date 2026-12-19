"""Finite spin diagonalization of centred stress and the free transition sum."""
from functools import reduce
import numpy as np


I=np.eye(2)
X=I[::-1]
Z=np.diag([1.,-1.])
Y=1j*X@Z
def kron(*w):
    return reduce(np.kron,w)


def bond(h):
    xx,xy,yx,yy,z=h
    return (xx*kron(X,X)+xy*kron(X,Y)+yx*kron(Y,X)+yy*kron(Y,Y)
            +z*(kron(I,Z)+kron(Z,I))/2)


def decompose(h):
    b=h.reshape(2,2,2,2)
    s=h.trace()/4
    l=np.trace(b,axis1=1,axis2=3)/2-s*I
    r=np.trace(b,axis1=0,axis2=2)/2-s*I
    return l+r,h-s*np.eye(4)-kron(l,I)-kron(I,r)


def cells(L,h,raw=False):
    def shifts(O):
        O=kron(O,np.eye(2**L//len(O))).reshape([2]*(2*L))
        for j in range(L):
            perm=list(np.roll(np.arange(L),j))
            yield O.transpose(perm+[x+L for x in perm]).reshape(2**L,2**L)
    if raw:
        return np.array(list(shifts(h)))
    A,B=decompose(h)
    S,W=map(lambda O:np.array(list(shifts(O))),(A,B))
    return S+(W+np.roll(W,1,axis=0))/2


def measure(v,c,m):
    G=np.tensordot(np.exp(2j*np.pi*m*np.arange(len(c))/len(c)),c,axes=1)
    E,U=v
    amp=U[:,1:].conj().T@(G@U[:,0])
    return np.linalg.norm(amp/(E[1:]-E[0]))**2/len(c)


def theory(L,h,parity,m,flip=False):
    xx,xy,yx,yy,z=h
    A=np.array([[0.,-2*z],[2*z,0.]])
    B=2*np.array([[yx,yy],[-xx,-xy]])
    k=2*np.pi*(np.arange(L)+(parity==1)*.5)/L
    ph=np.exp(1j*k[:,None,None])
    K=1j*(A+ph*B-ph.conj()*B.T)
    E,U=np.linalg.eigh(K)
    assert np.min(abs(E))>1.e-9
    # A spin sector can require the lowest one-quasiparticle excitation.
    ground=E[E<0].sum()/2
    e=E[:,:,None]
    f=np.roll(E,-m,axis=0)[:,None,:]
    filled=E<0
    if flip:
        i,a=np.unravel_index(np.argmin(np.where(filled,np.inf,E)),E.shape)
        j=(-i-(parity==1))%L
        b=np.argmin(abs(E[j]+E[i,a]))
        assert abs(E[j,b]+E[i,a])<1.e-12
        filled[i,a],filled[j,b]=True,False
        ground+=E[i,a]
    keep=filled[:,:,None]&~np.roll(filled,-m,axis=0)[:,None,:]&(f>e)
    num=np.abs(U.conj().swapaxes(1,2)@np.roll(U,-m,axis=0))**2
    R=(e+f)[keep]/(2*(f-e)[keep])
    F=np.sum(num[keep]*R*R)/(2*L)
    if not flip:
        assert F<=min(m,L-m)/(16*L)*(4+2*np.pi)+1.e-14
    return F,ground


def xx(L,m,shift=0.):
    q=2*np.pi*m/L
    t=(np.arange(m)+.5-m/2)*(2*np.pi/L)
    # Raw hopping is bond-centred. Add the diagonal gradient if requested.
    return np.sum((np.tan(t)/np.tan(q/2))**2 if shift is None else
                  (np.tan(t)/np.sin(q/2))**2+shift**2/np.cos(t)**2)/(4*L)


def test(L,h):
    b=bond(h)
    G=cells(L,b)
    A=.43*X-.71*Y+.53*Z
    J=cells(L,b+kron(A,I)-kron(I,A)+.27*np.eye(4))
    np.testing.assert_allclose(G,J,atol=1.e-14)
    E,U=np.linalg.eigh(G.sum(axis=0))
    assert E[1]-E[0]>1.e-7
    par=round((U[:,0].conj()@(kron(*([Z]*L))@U[:,0])).real)
    assert abs(par)==1
    flipped=(h==CHIRAL and L==4)
    if flipped:
        sea,vac=theory(L,h,par,1)
        assert E[0]-vac>.16 and abs(sea-measure((E,U),G,1))>.001
        print("incompatible sea: energy excess %.8g, response mismatch %.8g"%
              (E[0]-vac,abs(sea-measure((E,U),G,1))))
    for m in range(1,L):
        val,ground=theory(L,h,par,m,flipped)
        assert abs(E[0]-ground)<1.e-10
        exact=measure((E,U),G,m)
        assert abs(val-exact)<1.e-10
        if h==XX and m<L//2:
            assert abs(xx(L,m,None)-exact)<1.e-11
            for shift in (0.,1.,3.):
                n=(I-Z)/2
                raw=cells(L,b+shift*(kron(n,I)-kron(I,n)),raw=True)
                assert abs(xx(L,m,shift)-measure((E,U),raw,m))<1.e-10
    print("L",L,"bond",h,"parity",par,"all nonzero momenta agree within 1e-10")


CHIRAL=(-.6,.7,-.35,-.48,.16)
XX=(-.5,0.,0.,-.5,0.)
if __name__=="__main__":
    for L in (4,6,8):
        for h in [XX,(-1.,0.,0.,0.,1.),(-.9,.2,-.11,-.4,.24),CHIRAL]:
            test(L,h)
    for m in (1,2,4,32):
        L=4096
        print("L",L,"m",m,"12 L F/m centred, raw, raw+gradient",
              *(f"{12*L/m*xx(L,m,a):.9f}" for a in (None,0.,1.)))
