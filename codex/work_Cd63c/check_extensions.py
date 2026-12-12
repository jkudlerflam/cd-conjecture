"""Check the plane with physical parity, wall spectra and extension bounds."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

X = np.array([[0,1],[1,0]],dtype=complex)
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1.,-1.])
I = np.eye(2)


def axial(jx,jy,jz,d,b):
    return (jx*np.kron(X,X)+jy*np.kron(Y,Y)+jz*np.kron(Z,Z)
            +d*(np.kron(X,Y)-np.kron(Y,X))+b/2*(np.kron(I,Z)+np.kron(Z,I)))


def ring(n, h):
    x = np.arange(1 << n)
    H = csr_matrix((x.size,x.size),dtype=complex)
    for j in range(n):
        k = (j+1)%n
        cols = 2*((x>>j)&1)+((x>>k)&1)
        for flip in range(4):
            amp = h[cols ^ flip,cols]
            y = x ^ ((flip>>1)<<j) ^ ((flip&1)<<k)
            H += csr_matrix((amp,(y,x)), shape=H.shape)
    return H


def walls(n,jx,jy,jz,d,b):
    a = -np.sign(jx)
    indices = np.array([s for s in range(1<<n) if (-1)**bin(s).count('1') == a**n])
    spectra = []
    for twist in (1,-1):
        H = np.zeros((1<<n,1<<n),dtype=complex)
        for s in indices:
            for i in range(n):
                z = 1-2*((s>>i)&1)
                f1 = (1<<((i-1)%n)) ^ (1<<i)
                f2 = (1<<i) ^ (1<<((i+1)%n))
                e1 = twist if i == 0 else 1
                e2 = twist if i == n-1 else 1
                H[s,s] -= abs(jx)*z
                H[s^f1^f2,s] += (jz-a*jy*z)*e1*e2
                H[s^f2,s] -= 1j*a*d*z*e2
                H[s^f1,s] += (b+1j*a*d*z)*e1
        assert np.allclose(H,H.T.conj())
        spectra.extend(np.linalg.eigvalsh(H[np.ix_(indices,indices)]))
    return np.sort(spectra)


def fermions(n,jx,jy,d,b):
    answers = []
    for p in (1,-1):
        k = 2*np.pi*(np.arange(n)+(p+1)/4)/n
        e = {1:0., -1:np.inf}
        for z in k[k <= np.pi+1.e-10]:
            u = (jx+jy)*np.cos(z)-b
            if abs(np.sin(z)) < 1.e-10:
                ec, oc = -u, u
            else:
                ec = -2*np.hypot(u, (jx-jy)*np.sin(z))
                oc = -4*abs(d*np.sin(z))
            e = {q:min(e[q]+ec,e[-q]+oc) for q in e}
        answers.append(e[p])
    return min(answers)


def energy(n,h,rng):
    H = ring(n,h)
    if n<=7:
        return np.linalg.eigvalsh(H.toarray())[0]
    val, vec = eigsh(H, k=1, which='SA', v0=rng.normal(size=1<<n), tol=1.e-12)
    assert np.linalg.norm(H@vec[:,0]-val[0]*vec[:,0]) < 1.e-8
    return val[0]


def main():
    rng = np.random.default_rng(63003)
    errors = []
    test = []
    for _ in range(6):
        x,y,d,b = rng.uniform(-1,1,4)
        h = axial(x,y,0,d,b)
        for n in range(2,9):
            errors.append(abs(energy(n,h,rng)-fermions(n,x,y,d,b)))
        test.append((h,max(abs(x+y),abs(x-y),2*abs(d)),np.pi**2/4+2*np.pi))
    for s in (-1.,1.):
        params = (s,.012,-.018,.008,-.01)
        assert sum(abs(v) for v in params[1:])+abs(params[3]) < 1/(6*np.e)
        h = axial(*params)
        test.append((h,1.,12.))
        for n in range(3,8):
            eig = np.linalg.eigvalsh(ring(n,h).toarray())
            errors.append(np.max(abs(eig-walls(n,*params))))
    for _ in range(3):
        v = sum(rng.uniform(-1,1)*np.kron(a,b) for a in (X,Y,Z) for b in (X,Y,Z))
        v = v / (4.1*np.e*np.linalg.norm(v,1))
        test.append((v-(np.kron(Z,I)+np.kron(I,Z))/2,1.,4.5))
    count = 0
    for h, lower, constant in test:
        for n in range(2,7):
            q = n*(energy(2*n,h,rng)-2*energy(n,h,rng))/lower
            assert q <= constant + 1.e-7
            count += 1
    assert max(errors)<1.e-9
    print(f'{len(errors)} formula or spectrum checks, max error {max(errors):.4g}, '
          f'{count} extension doublings')

if __name__ == '__main__':
    main()
