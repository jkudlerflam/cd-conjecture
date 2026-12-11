"""Independent rebuild of chainbound sec. 3.1 at m=2 (own shells, own frame, own effective-H code).
Target: K = Heisenberg  sum_a s^a (x) s^a (Pauli/2 basis).  Checks: (i) 2nd-order connected bond = lam^2 K;
(ii) the O(lam^4) correction to the two-site connected J tensor: is it XYZ (no residual U(1))?"""
import numpy as np, sys
from adv5 import osr
sx=np.array([[0,1],[1,0.]]);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1.,-1])
T=[sx/np.sqrt(2),sy/np.sqrt(2),sz/np.sqrt(2)]
def build(seed, q=1.7, K=np.eye(3)):
    rs=np.random.default_rng(seed); S=3
    D=1+q**np.arange(S)*0.5; Dp=1.3+q**np.arange(S)*0.6
    C=1/(D[:,None]+Dp[None,:])
    U,sv,Vt=np.linalg.svd(C); Q,_=np.linalg.qr(rs.normal(size=(S,S)))
    Xh=U@np.diag(sv**-0.5)@Q; Yh=-Vt.T@np.diag(sv**-0.5)@Q@K   # balanced, own Q and shells
    assert np.allclose(Xh.T@C@Yh,-K)
    m=2; n=m+2*S
    A=np.zeros((n,n),complex); B=np.zeros((n,n),complex); H0=np.zeros(n)
    for s in range(S):
        X=sum(Xh[s,mu]*T[mu] for mu in range(3)); w,V=np.linalg.eigh(X); X=X-w[0]*np.eye(2)
        w,V=np.linalg.eigh(X); v=np.sqrt(w[1])*V[:,1]           # rank 1
        e=m+s; A[e,:m]=v.conj(); A[:m,e]=v; H0[e]=D[s]
        Y=sum(Yh[s,mu]*T[mu] for mu in range(3)); w,V=np.linalg.eigh(Y); Y=Y-w[0]*np.eye(2)
        w,V=np.linalg.eigh(Y); v=np.sqrt(w[1])*V[:,1]
        e=m+S+s; B[e,:m]=v.conj(); B[:m,e]=v; H0[e]=Dp[s]
    return A,B,np.diag(H0),n
def heff2(A,B,H0,n,lam):
    I=np.eye(n); H=lam*np.kron(A,B)+np.kron(H0,I)+np.kron(I,H0)
    w,V=np.linalg.eigh(H); P=np.zeros(n*n,bool)
    for a in range(2):
        for b in range(2): P[a*n+b]=True
    Vl=V[P][:, :4]                 # components of the 4 lowest states on the low space
    # des Cloizeaux: orthonormalise
    G=Vl.conj().T@Vl; ev,U=np.linalg.eigh(G); Gm=U@np.diag(ev**-0.5)@U.conj().T
    W=Vl@Gm; return W@np.diag(w[:4])@W.conj().T
seed=int(sys.argv[1]) if len(sys.argv)>1 else 3
A,B,H0,n=build(seed)
print("UV connected OSR:",osr(lam_bond:=0.01*np.kron(A,B)+np.kron(H0,np.eye(n)),n)[0],"n=",n,
      "||A||,||B||=",np.linalg.norm(A,2).round(2),np.linalg.norm(B,2).round(2))
P=[sx,sy,sz]
lam0=1/(np.linalg.norm(A,2)*np.linalg.norm(B,2))
for lam in [0.2*lam0,0.1*lam0,0.05*lam0,0.025*lam0]:
    He=heff2(A,B,H0,n,lam)/lam**2
    J=np.array([[np.trace(He@np.kron(P[a],P[b])).real/4 for b in range(3)] for a in range(3)])
    Js=(J+J.T)/2; Ja=(J-J.T)/2
    ev=np.linalg.eigvalsh(Js)
    print(f"eps={lam/lam0:.3f}: J_sym eigenvalues {np.round(ev,6)}; (ev-mean)/lam^2 = {np.round((ev-ev.mean())/lam**2,2)}; "
          f"DM |Ja|/lam^2={np.abs(Ja).max()/lam**2:.2f}; field terms/lam^2: "
          f"{np.round([np.trace(He@np.kron(P[a],np.eye(2))).real/4/lam**2 for a in range(3)],2)}")
