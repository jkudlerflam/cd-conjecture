import numpy as np, sys
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
m=int(sys.argv[1]) if len(sys.argv)>1 else 2
# traceless orthonormal Hermitian basis (tr T T = 1)
def basis(m):
    T=[]
    for a in range(m):
        for b in range(a+1,m):
            M=np.zeros((m,m),complex);M[a,b]=M[b,a]=1/np.sqrt(2);T.append(M)
            M=np.zeros((m,m),complex);M[a,b]=-1j/np.sqrt(2);M[b,a]=1j/np.sqrt(2);T.append(M)
    for k in range(1,m):
        d=np.zeros(m);d[:k]=1;d[k]=-k;d/=np.linalg.norm(d);T.append(np.diag(d).astype(complex))
    return T
T=basis(m);S=len(T)
# random target bond (Hermitian, arbitrary) and its connected coupling matrix
Ht=rng.normal(size=(m*m,m*m))+1j*rng.normal(size=(m*m,m*m));Ht=(Ht+Ht.conj().T)/2
K=np.array([[np.trace(np.kron(Tm,Tn)@Ht).real for Tn in T] for Tm in T])
D=2.0**np.arange(S)*(1+0.3*rng.random(S)); Dp=2.0**np.arange(S)*(1+0.3*rng.random(S))+0.5
C=1/(D[:,None]+Dp[None,:])
U,s,Vt=np.linalg.svd(C);Q,_=np.linalg.qr(rng.normal(size=(S,S)))
Xh=U@np.diag(s**-.5)@Q; Yh=-Vt.T@np.diag(s**-.5)@Q@K
print("cauchy resid",np.abs(Xh.T@C@Yh+K).max(),"cond",np.linalg.cond(C))
def mk(coefs):
    Xs=[]
    for c in coefs:
        M=sum(ci*Ti for ci,Ti in zip(c,T)); M=M-np.linalg.eigvalsh(M).min()*np.eye(m); Xs.append(M)
    return Xs
Xs=mk(Xh);Ys=mk(Yh)
def build(Xs):
    vecs=[];shell=[]
    for si,X in enumerate(Xs):
        w,v=np.linalg.eigh(X)
        for wi,vi in zip(w,v.T):
            if wi>1e-12: vecs.append(np.sqrt(wi)*vi);shell.append(si)
    return vecs,shell
va,sa=build(Xs);vb,sb=build(Ys)
n=m+len(va)+len(vb)
A=np.zeros((n,n),complex);B=np.zeros((n,n),complex);H0=np.zeros(n)
for k,(v,si) in enumerate(zip(va,sa)):
    e=m+k;A[e,:m]=v.conj();H0[e]=D[si]
for k,(v,si) in enumerate(zip(vb,sb)):
    e=m+len(va)+k;B[e,:m]=v.conj();H0[e]=Dp[si]
A=A+A.conj().T;B=B+B.conj().T
print("m",m,"n",n,"bound",m+2*(m-1)*(m*m-1))
# check X_s reconstruct
for si in range(S):
    Pi=np.diag([1.0 if (m<=i<m+len(va) and sa[i-m]==si) else 0 for i in range(n)])
    assert np.allclose((A@Pi@A)[:m,:m],Xs[si])
def heff(L,lam):
    I=np.eye(n);H=0
    def op(o,j):
        r=np.array([[1.]]);
        for k in range(L): r=np.kron(r,o if k==j else I)
        return r
    for j in range(L): H=H+op(np.diag(H0).astype(complex),j)
    for j in range(L-1): H=H+lam*op(A,j)@op(B,j+1)
    w,v=np.linalg.eigh(H)
    # low space projector: all sites in L
    idx=np.array([i for i in range(n**L) if all(((i//n**(L-1-k))%n)<m for k in range(L))])
    O=v[idx,:m**L]
    G=O@O.conj().T;gw,gu=np.linalg.eigh(G);Gm=gu@np.diag(gw**-.5)@gu.conj().T
    return Gm@O@np.diag(w[:m**L])@O.conj().T@Gm
def conn2(h):
    return np.array([[np.trace(np.kron(Tm,Tn)@h).real for Tn in T] for Tm in T])
for lam in [float(x) for x in (sys.argv[4] if len(sys.argv)>4 else "0.004,0.002,0.001").split(",")]:
    he=heff(2,lam)/lam**2
    Kc=conn2(he)
    print("lam",lam,"eps",lam*np.linalg.norm(A,2)*np.linalg.norm(B,2),"|Kc-K|",np.abs(Kc-K).max(),"|K|",np.abs(K).max())
if m==2 and len(sys.argv)>3:
    lam=float(sys.argv[3])
    h3=heff(3,lam)/lam**2
    # predicted: h_eff2 on (12) + (23)
    he=heff(2,lam)/lam**2  # includes one-site terms of 2-site open chain; compare connected 3-body part only
    # remove all 1- and 2-body: compute 3-body connected component via projection onto T⊗T⊗T
    Tf=[np.eye(m)/np.sqrt(m)]+T
    c3=max(abs(np.trace(np.kron(np.kron(a,b),c)@h3)) for a in T for b in T for c in T)
    c13=max(abs(np.trace(np.kron(np.kron(a,np.eye(m)/np.sqrt(m)),c)@h3)) for a in T for c in T)
    print("3-site: max 3-body coeff",c3,"max (1,3) coeff",c13,"vs K",np.abs(K).max())
