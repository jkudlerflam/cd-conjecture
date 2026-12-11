import numpy as np, itertools, sys
from scipy import sparse
from scipy.sparse.linalg import eigsh
def ham(L,N,V,phi,flux=0.0):
    states=[sum(1<<i for i in c) for c in itertools.combinations(range(L),N)]
    idx={s:i for i,s in enumerate(states)}
    R=[];C=[];D=[]
    for a,s in enumerate(states):
        occ=[(s>>i)&1 for i in range(L)]
        R.append(a);C.append(a);D.append(V*sum(occ[i]*occ[(i+1)%L] for i in range(L)))
        # term amp * c^dag_i c_j  for (i,j,amp)
        for x in range(L):
            for (i,j,amp) in ((x+1,x,-1.0),(x,x+1,-1.0),(x,x+2,np.exp(-1j*phi)),(x+2,x,np.exp(1j*phi))):
                i%=L; j%=L
                if not occ[j] or occ[i]: continue
                lo,hi=min(i,j),max(i,j)
                sgn=(-1)**sum(occ[lo+1:hi])
                t=s^(1<<j)^(1<<i)
                R.append(idx[t]);C.append(a);D.append(amp*sgn)
    H=sparse.coo_matrix((D,(R,C)),shape=(len(states),)*2).tocsr()
    assert abs(H-H.conj().T).max()<1e-12
    return H
def e0(L,N,V,phi):
    if N==0: return 0.0
    H=ham(L,N,V,phi)
    return eigsh(H,k=1,which='SA',tol=1e-10)[0][0].real
L=int(sys.argv[1]); phi=float(sys.argv[2])
for V in [float(v) for v in sys.argv[3:]]:
    Es={N:e0(L,N,V,phi) for N in range(1,L//2+1)}
    # convex hull check: is E(L/4) on the lower convex hull of (N,E(N)) incl. (0,0)?
    pts=[(0,0.0)]+sorted(Es.items()); n0=L//4
    worst=min(((N2-n0)*E1+(n0-N1)*E2)/(N2-N1)-Es[n0] for (N1,E1) in pts for (N2,E2) in pts if N1<n0<N2)
    print('L',L,'phi',phi,'V',V,'E(L/4)/L',Es[n0]/L,'hull - E (neg => PS/nonconvex):',worst, 'd2E',Es[n0+1]+Es[n0-1]-2*Es[n0],flush=True)
