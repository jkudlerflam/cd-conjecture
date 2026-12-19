"""Two fixed Fourier modes, including a frustrated and a charged spin ground."""
import numpy as np
from qubit import CHIRAL, XX, bond, cells, decompose, kron, Z, I, X, Y


def symbol(h, k):
    xx,xy,yx,yy,z = h
    A = np.array([[0.,-2*z],[2*z,0.]])
    B = 2*np.array([[yx, yy], [-xx,-xy]])
    p = np.exp(1j*k[:,None,None])
    return 1j*(A+p*B-p.conj()*B.T)


def grid(h, L, parity):
    shift = int(parity == 1)
    k = 2*np.pi*(np.arange(L)+shift/2)/L
    E, V = np.linalg.eigh(symbol(h,k))
    # Self-conjugate momenta determine the parity of the vacuum.
    # Each signed eigenvalue crossing changes the parity. For paired
    # momenta, a negative count of 0 or 2 replaces the usual 1.
    P = 1
    for i in [0, (L-shift)//2]:
        if (2*i+shift)%L == 0:
            z = h[-1]-(h[0]+h[3])*np.cos(k[i])
            if z > 0:
                P *= -1
    paired = 2*np.arange(L)+shift
    changes = (np.sum(E<0,axis=1) != 1) & (paired>0) & (paired<L)
    P *= (-1)**int(np.sum(changes))
    return E, V, P


def scale(h):
    a,b = decompose(bond(h))
    return 2*np.linalg.norm(a,2)+4*np.linalg.norm(b,2)


def response(E,V,D,m,J):
    L = len(E)
    q = 2*np.pi*m/L
    e = E[:,:,None]
    f = np.roll(E,-m,axis=0)[:,None,:]
    gap = f-e
    amp = np.abs(V.conj().swapaxes(1,2)@np.roll(V,-m,axis=0))**2
    mask = gap >= J*abs(q)**1.5
    diff = D[:,:,None].astype(float)-np.roll(D,-m,axis=0)[:,None,:]
    return 6/abs(m)*np.sum((amp*diff)[mask]*((e+f)[mask]/(2*gap[mask]))**2)


def choose(h,L):
    results = []
    for p in (1,-1):
        E,V,P = grid(h,L,p)
        assert abs(E).min() > 1.e-11
        D = E<0
        ground = E[D].sum()/2
        if P != p:
            i,a = np.unravel_index(np.argmin(np.where(D,np.inf,E)),E.shape)
            j = (-i-int(p==1))%L
            b = np.argmin(abs(E[j]+E[i,a]))
            assert abs(E[i,a]+E[j,b]) < 1.e-11
            D[i,a],D[j,b] = True,False
            ground += E[i,a]
        results.append((ground,p,P != p,E,V,D))
    return min(results,key=lambda row:row[0])


def spin(h,L):
    ground,p,forced,E,V,D = choose(h,L)
    c = cells(L,bond(h))
    e,u = np.linalg.eigh(c.sum(axis=0))
    assert abs(e[0]-ground)<1.e-10 and e[1]-ground>1.e-9
    assert abs(np.vdot(u[:,0],kron(*([Z]*L))@u[:,0])-p)<1.e-10
    peak = 0.
    for m in [-3,-2,-1,1,2,3]:
        q = 2*np.pi*m/L
        G = np.tensordot(np.exp(1j*q*np.arange(L)),c,axes=1)
        gap = e-e[0]
        # Use a smaller prefactor to keep a pass band on tiny rings.
        J = .013*scale(h)
        keep = gap >= J*abs(q)**1.5
        w = (u[:,keep].conj().T@(G@u[:,0]))/gap[keep]
        ref = 12/abs(m)*np.linalg.norm(w)**2
        err = abs(response(E,V,D,m,J)-ref)
        peak = max(peak,err)
        assert err<1.e-9,err
    print(L,h,p,"forced",forced,"six direct spin errors < 1e-9")


def table(h,L,expected):
    ground,p,forced,E,V,D = choose(h,L)
    accum = []
    for sign in (1,-1):
        a,b,c = [response(E,V,D,sign*m,scale(h)) for m in (1,2,3)]
        accum.extend([(4*b-a)/3,(9*c-a)/8])
        if sign==1:
            print(L,p,int(forced)," ".join("%.8f"%v for v in (a,b,c)),end=" ")
    err = max(abs(x-expected) for x in accum)
    if L>5000:
        assert err<.002,err
    print("%.8f %.8f max_error %.3g" % (accum[0],accum[1],err))


def degenerate(h,L):
    c = cells(L,bond(h))
    e,u = np.linalg.eigh(c.sum(axis=0))
    base = u[:,e-e[0]<1.e-10]
    assert base.shape[1]>1
    rng = np.random.default_rng(884)
    psi = base@(rng.normal(size=base.shape[1])+1j*rng.normal(size=base.shape[1]))
    psi /= np.linalg.norm(psi)
    z = kron(*([Z]*L))
    pieces = []
    for p in (1,-1):
        state = (psi+p*(z@psi))/2
        if np.linalg.norm(state)<1.e-10:
            continue
        k = 2*np.pi*(np.arange(L)+.5*(p==1))/L
        E,U = np.linalg.eigh(symbol(h,k))
        gamma = np.array([[kron(*([Z]*j+[a]+[I]*(L-j-1)))@state
                            for a in (X,Y)] for j in range(L)])
        fourier = np.exp(-1j*np.outer(k,np.arange(L)))/np.sqrt(2*L)
        b = U.conj().swapaxes(1,2)@np.einsum("kj,jad->kad",fourier,gamma)
        D = b@b.conj().swapaxes(1,2)
        pieces.append((E,U,D))
    for m in [-3,-2,-1,1,2,3]:
        q = 2*np.pi*m/L
        cut = .013*scale(h)*abs(q)**1.5
        G = np.tensordot(np.exp(1j*q*np.arange(L)),c,axes=1)
        keep = e-e[0]>=cut
        w = (u[:,keep].conj().T@(G@psi))/(e[keep]-e[0])
        val = 0.
        for E,U,D in pieces:
            f = np.roll(E,-m,axis=0)[:,:,None]
            r = E[:,None,:]
            mask = f-r>=cut
            A = np.roll(U,-m,axis=0).conj().swapaxes(1,2)@U
            A *= np.divide(f+r,2*(f-r),where=mask,out=np.zeros_like(A.real))
            B = A.conj().swapaxes(1,2)
            val += np.trace(D@(B@A-np.roll(A@B,m,axis=0)),axis1=1,axis2=2).sum()/2
        assert abs(val-np.vdot(w,w))<1.e-9,(val,np.vdot(w,w))
    print(L,h,"rank",base.shape[1],"random ground, six commutator errors < 1e-9")


if __name__ == "__main__":
    frustrated = (1.,0.,0.,0.,-.5)
    xx = XX[:-1]+(.373,)
    for L in (7,8,9):
        for h in (xx, CHIRAL, frustrated):
            spin(h,L)
    for h in [(0.,0.,.5,0.,0.), XX, XX[:-1]+(1.,)]:
        degenerate(h,7)
    print("L parity forced S1 S2 S3 C2 C3 and worst absolute error over both signs")
    for h,c in ((xx,1.),(CHIRAL,1.),(frustrated,0.)):
        print(h,"target",c)
        for length in (257,1025,4097,16385,65537):
            table(h,length,c)
