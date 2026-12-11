import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, itertools, sys
s,g,seed=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
rng=np.random.default_rng(seed); v=rng.normal(size=(16,16)); v=(v+v.T)/2
L=2*s+g+2; n=2**s; m=n*n
X=list(range(1,1+s)); Y=list(range(1+s+g,1+2*s+g))
def code(cfg): return int(sum(c*4**(L-1-i) for i,c in enumerate(cfg)))
W=list(itertools.product([1,2],repeat=s))
pid=[]
for a in W:
  for b in W:
    cfg=[0]*L
    for k,x in enumerate(X): cfg[x]=a[k]
    for k,y in enumerate(Y): cfg[y]=b[k]
    pid.append(code(cfg))
N=4**L
V=sp.csr_matrix((N,N))
for i in range(L-1):
  V=V+sp.kron(sp.kron(sp.identity(4**i),sp.csr_matrix(v)),sp.identity(4**(L-i-2)))
d=np.ones(N); d[pid]=0
res={}
for lam in [0.005,0.01,0.02]:
  H=sp.diags(d)+lam*V
  # shift-invert around 0 to get P-like states
  E,U=sla.eigsh(H.tocsc(),k=m,sigma=-0.3,tol=1e-14)
  A=U[pid,:]
  Hb=A@np.diag(E)@np.linalg.inv(A)   # Bloch effective H (non-hermitian)
  T=Hb.reshape(n,n,n,n); R=T.transpose(0,2,1,3).reshape(m,m)
  u=np.eye(n).reshape(-1)/np.sqrt(n); Pc=np.eye(m)-np.outer(u,u)
  sv=np.linalg.svd(Pc@R@Pc,compute_uv=False)
  Pm=np.zeros((m,m))
  for a in range(n):
    for b in range(n): Pm[b*n+a,a*n+b]=1
  Hs=(Hb+Hb.T)/2
  beta=(np.trace(Hs@Pm)-np.trace(Hs)*n/m)/(m-n*n/m)
  res[lam]=(sv,beta)
ls=sorted(res)
for i in range(m):
  e=[np.log(res[ls[j+1]][0][i]/res[ls[j]][0][i])/np.log(2) for j in range(2)]
  print(i,"%.3e"%res[ls[0]][0][i]," ".join("%.2f"%x for x in e))
print("beta",[ "%.3e"%res[l][1] for l in ls])
