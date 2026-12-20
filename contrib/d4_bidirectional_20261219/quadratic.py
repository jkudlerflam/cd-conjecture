"""Check both analytic mixed contractions against explicit physical extension maps."""
import numpy as np
from dimer import I, X, Z, k

Y = 1j*X@Z


def cliff(n):
    a, b = [], []
    P = np.diag([(-1.)**x.bit_count() for x in range(2**n)])
    for i in range(n):
        for ops, op in ((a, X), (b, Y)):
            ops.append(k(np.eye(2**(n-i-1)), op, P[:2**i, :2**i]))
    return np.array(a), np.array(b), P


def walk(n, h, mass, field, fee=0):
    # Construct the ungauged walk first. The first traversed bit is least significant.
    d = 2**n
    A = np.zeros(((n+1)*2*d,)*2)
    sig = []
    for j in range(n+1):
        for s in range(2):
            for b in range(d):
                i = (2*j+s)*d+b
                sig.append(1 if s else (-1)**(b % (2**j)).bit_count())
                A[i, i] = (1-2*s)*mass+(2*j-n)*field
                if j in (0,n) and not s:
                    A[i, i] += fee if n else fee*99/65
                if j < n:
                    for r in range(2):
                        t = b ^ ((s ^ r) << j)
                        l = (2*(j+1)+r)*d+t
                        val = h[r,s]*(1 if r else (-1)**((t >> j) & 1))
                        A[i,l] = A[l,i] = val
    e, V = np.linalg.eigh(A)
    return e, V, np.array(sig)[:,None]*V


def maps(n, left):
    d = 2**n
    J = np.zeros(((n+2)*4*d, (n+1)*2*d))
    F = np.zeros_like(J)
    for j in range(n+1):
        for s in (0,1):
            for b in range(d):
                i = (2*j+s)*d+b
                r = (2*(j+int(left))+s)*2*d
                J[r+(2*b if left else b+d),i] = 1
                if j == (0 if left else n):
                    l = 2*b+1-s if left else 4*(n+1)*d+b+s*d
                    F[l,i] = 1
    return np.array([J,F])


def submatrix(V, n, left):
    d = 2**n
    return V[:2*d] if left else V[-2*d:]


def sandwich(Q, M):
    return Q.conj().T@M@Q


def local(n, h, mass, field, s, walks, left, loss):
    E0, physical, prefix = walks[1]
    d = 2**n
    E = E0[0]
    assert abs(E0[d-1]-E) < 1e-10 < E0[d]-E
    a, b, P = cliff(n)
    smaller = np.linalg.eigh(sum(1j*b[i]@b[i+1] for i in range(n-1)))[1][:,:2**(n//2)]
    W = prefix[:d,:d].T
    W = W/np.linalg.norm(W[:,0])
    Q = W@smaller
    eye = np.eye(Q.shape[1])
    e, raw, gauged = walks[0 if loss else 2]
    k2 = n+(-1 if loss else 1)
    T = maps(n-int(loss), left)
    if loss:
        T = T.transpose(0,2,1)
    cols = raw.T@(T@(physical[:,:d]@Q))
    direct = cols.conj().transpose(0,2,1)[:,None]@(np.exp(-s*(e-E))[:,None]*cols)
    for i in (0,1):
        B = direct[i,i]
        assert np.linalg.norm(B-eye*B[0,0]) < 1e-10

    terminal = submatrix(prefix[:,:d]@W,n,left)
    rho = np.linalg.norm(terminal[:d,0])**2
    O = terminal[:d]/np.sqrt(rho)
    assert np.linalg.norm(O@O.T-np.eye(d)) < 1e-10
    u = terminal[d:]@O.T/np.sqrt(rho)
    delta = field if left else -field
    U = submatrix(gauged,k2,left)
    weights = (np.exp(-s*(e-E))/(E-delta-e) if loss else
               (np.exp(-s*(e-E))-np.exp(-s*delta))/(e-E-delta))
    G = (U*weights)@U.T
    d2 = 2**k2
    A, D = G[0,0], G[-1,-1]
    vec = np.einsum('ijk,jk->i',cliff(k2)[0],G[:d2,d2:])/d2
    (aa,bb),(cc,dd) = h.T if left else h
    if loss:
        x = a[0 if left else -1]
        r = np.einsum('i,ijk->jk',vec,a[1:] if left else a[:-1])
        M = rho*(aa*(A*x+r)+bb*x@(r@x+D*np.eye(d))
                 +u@(cc*x@(A*x+r)+dd*(r@x+D*np.eye(d))))/2
    else:
        y = vec[0 if left else -1]
        r = np.einsum('i,ijk->jk',vec[1:] if left else vec[:-1],a)
        M = rho*(-cc*r+((aa+bb)*A+(cc+dd)*y)*u+dd*u@r@u)
    pred = sandwich(O@smaller,M if left else -P@M)
    err = np.linalg.norm(direct[0,1]-pred)
    assert err < 1e-9, (n,h,s,left,loss,err)
    return err


if __name__ == "__main__":
    for n in (2,4):
        for h, mass, field in (([[-1,.25],[.25,-1]],-.4,0.),
                               ([[.93,.5],[-.2,.85]],.35,.05)):
            h = np.asarray(h)
            walks = [walk(r,h,mass,field) for r in range(n-1,n+2)]
            for s in (.2,1.,2.1):
                for left in (True,False):
                    for loss in (True,False):
                        local(n,h,mass,field,s,walks,left,loss)
            print(n, h.tolist(), "all twelve contractions passed")
