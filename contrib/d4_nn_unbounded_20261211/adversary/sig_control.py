import numpy as np, mpmath as mp, sys
sys.path.insert(0,'.')
mp.mp.dps=50
rng=np.random.default_rng(3)
def Tmp(hL,hR,readL,readR):
    hL=mp.matrix(hL.tolist()); hR=mp.matrix(hR.tolist())
    m=hL.rows; I=mp.eye(m)
    def kron(A,B):
        K=mp.matrix(A.rows*B.rows,A.cols*B.cols)
        for a in range(A.rows):
            for b in range(A.cols):
                for c in range(B.rows):
                    for d in range(B.cols):
                        K[a*B.rows+c,b*B.cols+d]=A[a,b]*B[c,d]
        return K
    H=kron(hL,I)+kron(I,hR); R=H**-1
    s=mp.matrix(m*m,1); s[0]=1; x=R*s
    T=mp.matrix(len(readL),len(readR))
    for a,i in enumerate(readL):
        y=mp.matrix(m*m,1)
        for p in range(m): y[i*m+p]=x[i*m+p]
        z=R*y
        for b,j in enumerate(readR):
            T[a,b]=-2*sum(x[p*m+j]*z[p*m+j] for p in range(m))
    S=T+T.T
    ev=mp.eigsy(S)[0]
    return [float(e) for e in ev]
for n in (3,4,5):
    m=n+1
    h=np.diag(1+rng.random(m))-0.4*(np.eye(m,k=1)+np.eye(m,k=-1))
    ev=Tmp(h,h,list(range(1,m)),list(range(1,m)))
    print("aligned same carrier n",n,"eigs of T+T^T",["%.3e"%e for e in ev])
    ev=Tmp(h,h,list(range(1,m))[::-1],list(range(1,m)))
    print("reflected            n",n,"eigs",["%.3e"%e for e in ev])
