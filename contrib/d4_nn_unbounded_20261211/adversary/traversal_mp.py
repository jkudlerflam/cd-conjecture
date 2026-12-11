"""High-precision (mpmath 80 digits) re-implementation of constructions_walls Proposition 3 geometry
(one vs two traversal letters), written from the description in D4_PORT.md / one_traversal_letter.py docstring.
Two-particle resolvent applied via eigenbases (X -> UL^T X UR / (eL_p+eR_q)), no dense Kronecker inverse."""
import mpmath as mp
mp.mp.dps=80
def rail(h,off,m,a,w):
    for i in range(m):
        h[off+i,off+i]=a
        if i<m-1: h[off+i,off+i+1]=h[off+i+1,off+i]=-w
def left(m,a,w,D,double):
    N=(4 if double else 3)*m; h=mp.zeros(N,N)
    rail(h,0,m,a+D,1); rail(h,m,m,a,w); rail(h,2*m,m,a,w)
    h[0,m]=h[m,0]=-1
    if double:
        rail(h,3*m,m,a+D,1); h[2*m,3*m]=h[3*m,2*m]=-1; sink=4*m-1
    else: sink=3*m-1
    return h,m-1,sink,(lambda r:(m+r,2*m+r))
def right(m,a,w):
    h=mp.zeros(2*m,2*m); rail(h,0,m,a,w); rail(h,m,m,a,w); return h,0,m,(lambda r:(r,m+r))
def T_matrix(Lt,Rt,n):
    hL,sL,kL,cL=Lt; hR,sR,kR,cR=Rt
    eL,UL=mp.eigsy(hL); eR,UR=mp.eigsy(hR); nL,nR=hL.rows,hR.rows
    def R2(X):
        Y=UL.T*X*UR
        for p in range(nL):
            for q in range(nR): Y[p,q]/=(eL[p]+eR[q])
        return UL*Y*UR.T
    src=mp.zeros(nL,nR); src[sL,sR]=1; snk=mp.zeros(nL,nR); snk[kL,kR]=1
    x=R2(src); y=R2(snk)
    def CLop(i,X):
        a,b=cL(i+1); Z=mp.zeros(nL,nR)
        for q in range(nR): Z[b,q]=X[a,q]
        return Z
    def CRop(j,X):
        a,b=cR(j); Z=mp.zeros(nL,nR)
        for p in range(nL): Z[p,b]=X[p,a]
        return Z
    def dot(A,B): return mp.fsum(A[p,q]*B[p,q] for p in range(nL) for q in range(nR))
    T=mp.zeros(n,n)
    for i in range(n):
        for j in range(n):
            T[i,j]=dot(y,CLop(i,R2(CRop(j,x))))+dot(y,CRop(j,R2(CLop(i,x))))
    return T
for n in (2,3,4):
    m=n+2
    for w,D in ((0.5,1e3),(0.3,1e4)):
        for double in (False,True):
            T=T_matrix(left(m,4,w,D,double),right(m,4,w),n)
            ev=mp.eigsy(T+T.T)[0]
            sig=sum(1 for e in ev if e>0)-sum(1 for e in ev if e<0)
            print(f"n={n} w={w} D={D:g} {'X_A+X_B' if double else 'single X'}: sig={sig:+d} eigs="+" ".join(mp.nstr(e,3) for e in ev),flush=True)
