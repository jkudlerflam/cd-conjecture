"""Offline checks for Cd63a. Run with python3 -B check_cd63a.py."""
import os
for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
            "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import permutations
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

rng = np.random.default_rng(63001)
tol = 2.e-7


def rand(shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def unit(x):
    return x/np.linalg.norm(x)


def outer(x):
    return np.outer(x, x.conj())


def trace_keep(rho, dims, keep):
    """Keep subsystems in the stated order."""
    other = [i for i in range(len(dims)) if i not in keep]
    order = list(keep)+other
    k = int(np.prod([dims[i] for i in keep]))
    env = rho.shape[0]//k
    tensor = rho.reshape(tuple(dims)*2)
    tensor = tensor.transpose(order+[i+len(dims) for i in order])
    return np.trace(tensor.reshape(k, env, k, env), axis1=1, axis2=3)


def sqrt_and_inverse(rho):
    w, u = np.linalg.eigh((rho+rho.conj().T)/2)
    assert w.min() > -1.e-10
    pos = w > 1.e-11
    v = u[:, pos]
    q = np.sqrt(w[pos])
    return (v*q) @ v.conj().T, (v/q) @ v.conj().T


def swap(d):
    return np.eye(d*d).reshape(d,d,d,d).transpose(1,0,2,3).reshape(d*d,d*d)


def alternating():
    d = 3
    eps = np.zeros((d,d,d))
    for perm in permutations(range(d)):
        n = sum(perm[i] > perm[j] for i in range(d) for j in range(i+1,d))
        eps[perm] = (-1)**n
    W = eps.reshape(9,3)/np.sqrt(2.)
    D = eps.flatten()/np.sqrt(6.)
    Pm = (np.eye(9)-swap(3))/2
    Pp = np.eye(9)-Pm
    R = np.kron(np.eye(d), Pm)
    H = np.kron(Pp, np.eye(d))
    np.testing.assert_allclose(W@W.T, Pm, atol=1e-14)
    err = np.linalg.norm(R@H@R-0.75*(R-outer(D)))
    assert err < 1e-13
    for e in np.eye(9):
        x = e.reshape(3,3)
        assert np.linalg.norm(trace_keep(W@x@W.T,(3,3),[0]) -
                              (np.trace(x)*np.eye(3)-x.T)/2) < 1e-13
    # Actual recovery on one triple. The original bond has zero energy.
    ab = trace_keep(outer(D), (3,3,3), [0,1])
    bc = trace_keep(outer(D), (3,3,3), [1,2])
    b = trace_keep(bc,(3,3),[0])
    rec = recover(ab, b, bc, 3, 3)
    energy = np.trace(rec@H).real
    assert energy >= 0.25-1.e-12
    assert np.linalg.norm(trace_keep(rec,(3,3,3),[1,2])-bc)<1e-12
    # The two helper restrictions in (3).
    worst = 0.
    for j in (1,2,3):
        for _ in range(12):
            if j == 3:
                y = np.kron(W,W) @ unit(rand((9,)))
            else:
                y = np.kron(W,np.eye(j*3)) @ unit(rand((3*j*3,)))
            psi = outer(y)
            dims = (3,3,j,3)
            aZ = trace_keep(psi,dims,[0,3])
            Z = trace_keep(psi,dims,[3])
            J = trace_keep(psi,dims,[2])
            lhs = np.linalg.norm(aZ-np.kron(np.eye(3)/3,Z))**2
            rhs = (np.vdot(J,J).real - np.vdot(Z,Z).real/3)/4.
            assert rhs >= 1/24-1e-12
            worst = max(worst,abs(lhs-rhs))
    assert worst<1e-12
    print(f"alternating pair  compression residual {err:.3g}  "
          f"helper residual {worst:.3g}  Petz cost {energy:.12f}")


def recover(ab,b,bc,da,dc):
    root,_ = sqrt_and_inverse(bc)
    _,inv = sqrt_and_inverse(b)
    K = np.kron(np.eye(da),root @ np.kron(inv,np.eye(dc)))
    return K @ np.kron(ab,np.eye(dc)) @ K.conj().T


def basis(d):
    out = []
    for i in range(d):
        m = np.zeros((d,d),complex)
        m[i,i] = 1.
        out.append(m)
        for j in range(i):
            m = np.zeros((d,d),complex)
            m[i,j] = 1./np.sqrt(2.)
            out.extend([m+m.T,1j*(m-m.T)])
    return out


def ring_matrix(h,d,n):
    """Sparse construction in computational basis. Includes both L=2 bonds."""
    rows = []
    cols = []
    vals = []
    allcols = np.arange(d**n)
    for i in range(n):
        p,q = d**(n-1-i), d**(n-1-((i+1)%n))
        code = (allcols//p%d)*d + allcols//q%d
        for a in range(d*d):
            c = allcols[code==a]
            for b in np.flatnonzero(h[:,a]):
                shift = (b//d-a//d)*p+(b%d-a%d)*q
                rows.append(c+shift)
                cols.append(c)
                vals.append(np.full(c.shape,h[b,a]))
    H = sp.coo_matrix((np.concatenate(vals),
                      (np.concatenate(rows),np.concatenate(cols))),shape=(d**n,)*2)
    return H.tocsr()


def lowest(H):
    if H.shape[0]<=128:
        vals,vec = np.linalg.eigh(H.toarray())
        return vals[0],vec[:,0]
    v0 = rand((H.shape[0],))
    if not np.iscomplexobj(H.data):
        v0 = v0.real
    vals,vec = eigsh(H, k=1,which='SA',tol=1e-11,v0=v0)
    assert np.linalg.norm(H@vec[:,0]-vals[0]*vec[:,0]) < 1e-7
    return vals[0],vec[:,0]


def local_Y(rho_ab, a):
    d = a.shape[0]
    b = rho_ab.shape[0]//d
    return np.einsum('ij,jxiy->xy',a,rho_ab.reshape(d,b,d,b))


def step_checks(rho,d,L,h,order):
    """Order starts with A, its neighbor, then a possibly disconnected memory."""
    abcs = trace_keep(rho,[d]*L,order)
    n = len(order)-2
    D = d**n
    ab = trace_keep(abcs,[d,D,d],[0,1])
    bc = trace_keep(abcs,[d,D,d],[1,2])
    b = trace_keep(bc,[D,d],[0])
    rb,ib = sqrt_and_inverse(b)
    rbc,ibc = sqrt_and_inverse(bc)
    out = recover(ab,b,bc,d,d)
    assert np.linalg.norm(bc-trace_keep(out,[d,D,d],[1,2])) < tol
    old2 = trace_keep(abcs,[d,d,D],[0,1])
    new2 = trace_keep(out,[d,d,D],[0,1])
    I = np.eye(d)
    def Q(X,Y):
        return (np.trace(X@rb@Y@rb) -
                np.trace(np.kron(X,I)@rbc@np.kron(Y,I)@rbc)).real
    def omega_norm(x,r):
        return np.trace(x@r@x@r).real
    tmax = 0.
    for a in basis(d):
        db = ib@local_Y(ab,a)@ib
        dbc = ibc@local_Y(abcs,a)@ibc
        diff_beta = omega_norm(dbc,rbc)-omega_norm(db,rb)
        residual = omega_norm(dbc-np.kron(db,I),rbc)
        tmax = max(tmax,abs(diff_beta-Q(db,db)-residual))
        assert diff_beta >= -tol
        for bb in basis(d):
            B = np.kron(bb,np.eye(D//d))
            measured = np.trace(np.kron(a,bb)@(old2-new2)).real
            diff_c = Q(B,B)
            assert diff_c >= -tol
            tmax = max(tmax,abs(measured-Q(db,B)))
            assert measured**2 <= diff_c*diff_beta+tol
    assert tmax < tol
    return tmax,abs(np.trace(h@(old2-new2)).real)


def ed():
    worst, max_telescope = 0.,0.
    count = 0
    cases = 0
    for d,limit in ((2,6),(3,4)):
        A = rand((d*d,d*d))
        h0 = A+A.conj().T
        h0 /= np.linalg.norm(h0,2)
        bonds = [("swap",swap(d)), ("complex",h0)]
        if d == 2:
            X = np.array([[0.,1.],[1.,0.]])
            Y = np.array([[0.,-1j],[1j,0.]])
            bonds.append(("XX", (np.kron(X,X)+np.kron(Y,Y))/2))
        for label,h in bonds:
            defects = []
            for L in range(2,limit+1):
                e,v = lowest(ring_matrix(h,d,L))
                e2,_ = lowest(ring_matrix(h,d,2*L))
                defects.append(L*(e2-2*e))
                cases += 1
                if label == "XX" and L%2==0:
                    assert abs(e+2/np.sin(np.pi/L)) < 1e-9
                    assert abs(e2+2/np.sin(np.pi/(2*L))) < 1e-9
                if L==2:
                    continue
                # Translation average, including for degenerate eigenvalues.
                vec = v.reshape([d]*L)
                rho = np.zeros((d**L,d**L),complex)
                for _ in range(L):
                    rho += outer(vec.ravel())/L
                    vec = np.moveaxis(vec,0,-1)
                hmean = np.trace(h@trace_keep(rho,[d]*L,[0,1])).real
                assert abs(L*hmean-e) < 1e-8
                for mix in (0.,0.04):
                    state = (1.-mix)*rho+mix*np.eye(d**L)/(d**L)
                    total = 0.
                    for n in range(1,L-1):
                        err,cost = step_checks(state,d,L,h,list(range(n+2)))
                        worst = max(worst,err)
                        total += cost
                        count += 1
                    assert total <= d**3*np.linalg.norm(h,2)+tol
                    max_telescope = max(max_telescope,total)
                    if L>=4:
                        order = [0,1,L-1,2]
                        err,_ = step_checks(state,d,L,h,order)
                        worst = max(worst,err)
                        count += 1
            print(f"d={d} {label:7s} L=2..{limit} L(E2L-2EL)  "+
                  " ".join(f"{x:.7f}" for x in defects))
    print(f"ED pairs {cases}  Petz tests {count}  maximum identity residual {worst:.3g}"
          f"  largest sum of absolute energy errors {max_telescope:.7f}")


def complementary():
    """Direct comparison of channels on opposite sides of the bond."""
    worst = 0.
    for d,L in ((2,6),(3,4)):
        for rank in (1,2):
            v = unit(rand((d,)))
            v = np.kron(v,unit(rand((d**(L-1),)))) if rank==1 else unit(rand((d**L,)))
            # Put the product factor away from the test bond in the singular case.
            v = np.moveaxis(v.reshape([d]*L),0,2).flatten()
            rho = outer(v)
            for n in range(1,L-1):
                def read(order):
                    D = d**(len(order)-2)
                    abc = trace_keep(rho,[d]*L,order)
                    ab = trace_keep(abc,[d,D,d],[0,1])
                    bc = trace_keep(abc,[d,D,d],[1,2])
                    b = trace_keep(ab,[d,D],[1])
                    out = recover(ab,b,bc,d,d)
                    return trace_keep(out,[d,d,D],[0,1])
                forward = read(list(range(n+2)))
                reverse = read([1,0]+list(range(L-1,n,-1)))
                F = swap(d)
                err = np.linalg.norm(forward-F@reverse@F)
                worst = max(worst,err)
    assert worst < 1.e-8
    print(f"pure complementary memory residual {worst:.3g}")


def qubit_test():
    chi = unit(np.array([0,1,-2,0,1,0,0,0],float))
    rho = outer(chi)
    ab = trace_keep(rho,[2]*3,[0,1])
    bc = trace_keep(rho,[2]*3,[1,2])
    b = trace_keep(rho,[2]*3,[1])
    out = recover(ab,b,bc,2,2)
    energy = np.trace(out[6:,6:])
    assert abs(energy-1/15)<1e-13
    # Small analogue of the short sector. One triple per ring, no header.
    L = 10
    state = np.zeros((2**L,2**L))
    for r in range(2,6):
        for i in range(L):
            idx = [2**(L-1-(i+j)%L) for j in (0,1,r)]
            state[np.ix_(idx,idx)] += outer(unit(np.array([1.,-2.,1.])))/(4*L)
    short_costs = []
    for n in range(1,5):
        abc = trace_keep(state,[2]*L,list(range(n+2)))
        D = 2**n
        ab = trace_keep(abc,[2,D,2],[0,1])
        bc = trace_keep(abc,[2,D,2],[1,2])
        b = trace_keep(ab,[2,D],[1])
        ids = [1<<(n-i) for i in range(n+1)]
        T = bc[np.ix_(ids,ids)]
        root,_ = sqrt_and_inverse(T)
        off = np.triu_indices(n+1,k=1)
        w = 1/(4*L)
        assert np.max(T[off])<=-w/6+1e-13
        assert np.max(root[off]-T[off]/2)<1e-12
        out = recover(ab,b,bc,2,2)
        cost = np.trace(out[3*D:,3*D:])
        assert cost>=w**3/864-1.e-14
        short_costs.append(cost)
    print(f"qubit selected cost {energy:.12f}  small short-sector minimum {min(short_costs):.8f}")



def selector():
    # Check the origin selection by direct diagonalization.
    for n in (4,6):
        u = np.pi/n
        U = np.array([[np.cos(u),-np.sin(u)],[np.sin(u),np.cos(u)]])
        singlet = np.array([0,1,-1,0])/np.sqrt(2)
        base = ring_matrix(outer(np.kron(np.eye(2),U)@singlet),2,n).toarray()
        spectrum = np.linalg.eigvalsh(base+np.diag(np.arange(2**n)//(2**(n-1))))
        assert abs(spectrum[0]) < 1e-12 and spectrum[1] > 1e-7
        mindup = min(np.linalg.eigvalsh(base+np.diag(np.arange(2**n)//(2**(n-1))
                    +np.arange(2**n)//(2**(n-1-i))%2))[0] for i in range(1,n))
        assert mindup > 1e-7
        print(f"spinor N={n}  zero energy {spectrum[0]:.3g}  "
              f"one-pin gap {spectrum[1]:.7f}  least two-pin energy {mindup:.7f}")
    # A classical path, merge, empty predecessor, and cycle with a tail.
    # Each edge carries a complex 2-by-2 unitary. Start 0, halt 2.
    t = 1.8
    forward = {0:1,1:2,3:2,4:5,5:4,6:5}
    gates = {i:np.linalg.qr(rand((2,2)))[0] for i in forward}
    rows = np.eye(14,dtype=complex)
    for i,j in forward.items():
        rows[2*j:2*j+2,2*i:2*i+2] -= t*gates[i]
    rows = rows[1:,:]  # pins the second start component to zero
    test = np.zeros((7,2),complex)
    test[0,0] = 1.
    for i in (0,1):
        test[i+1] = t*gates[i]@test[i]
    err = np.linalg.norm(rows@test.flatten())
    assert err<1.e-12 and np.linalg.matrix_rank(rows)==13
    print(f"directed row residual {err:.3g}  kernel dimension {14-np.linalg.matrix_rank(rows)}")


def geometry():
    R = 16
    L = R*R
    weights = np.zeros(L)
    for top in (L//2,2*R):
        for q in range(2,top+2):
            p = 1<<(q.bit_length()-2)
            assert 0<=q-2*p<2**p and L%p==0
            for r in (q,L+1-q):
                assert 2*p<=min(r,L+1-r)
                weights[r] += 1/(8*top)
    assert abs(weights.sum()-.5)<1e-13
    assert min(weights[2:])>=1/(4*L)
    assert min(weights[2:2*R+1])>=1/(16*R)
    assert min(weights[L+1-2*R:])>=1/(16*R)
    prefixes = np.cumsum(weights)
    for n in range(1,L):
        for j in range(n+1,L):
            assert prefixes[j]-prefixes[n] >= (j-n)/(4*L)
    counters = [0,0,0]
    for m in range(2,L//2+1):
        for u in range(1,m):
            for w in range(1,m-u+1):
                g = m-u-w
                left = (prefixes[m]-prefixes[u+g])/4
                right = (prefixes[L-w-g]-prefixes[L-m])/4
                if m < 2*R:
                    assert left>=w/(64*R)
                    counters[0]+=1
                elif max(u,w)>=R/4:
                    assert max(left,right)>=1/(64*R)
                    counters[1]+=1
                else:
                    assert g>=2*R-u-w and w+2*R+1<=L-g
                    counters[2]+=1
    print(f"geometry L={L}  joins {sum(counters)}  cases {counters}")
    for w in range(1,R//4):
        for start in range(4*R):
            cells = set((i-start)%(4*R) for i in range(w))
            a,b,c1,c2 = (int(i in cells) for i in (0,1,R,2*R))
            assert c1+c2+bool(a or b)<=1
            if b and not a:
                assert (-start)%(4*R)==1


if __name__=="__main__":
    alternating()
    selector()
    geometry()
    ed()
    complementary()
    qubit_test()
    print("all checks passed")
