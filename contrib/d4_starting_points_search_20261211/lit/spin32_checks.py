import numpy as np, itertools
s=1.5; m=np.arange(s,-s-1,-1); d=4
Sz=np.diag(m); Sp=np.zeros((d,d))
for i in range(1,d): Sp[i-1,i]=np.sqrt(s*(s+1)-m[i]*(m[i]+1))
Sx=(Sp+Sp.T)/2; Sy=(Sp-Sp.T)/(2j)
X=sum(np.kron(A,A) for A in (Sx,Sy,Sz)).real
ev={0:-15/4,1:-11/4,2:-3/4,3:9/4}
I=np.eye(16)
def P(S):
    M=I.copy()
    for S2,x in ev.items():
        if S2!=S: M=M@(X-x*I)/(ev[S]-x)
    return M
Psw=np.zeros((16,16))
for a in range(4):
    for b in range(4): Psw[b*4+a,a*4+b]=1
print("swap = P3+P1-P2-P0:",np.allclose(Psw,P(3)+P(1)-P(2)-P(0)))
# SU(4) poly from 2311.08099
H=81*X-44*X@X-16*X@X@X
c=np.polyfit([0],[0],0)
# check H = a*swap + b
a=(H[0,0]-H[5,5]) ; 
A=np.c_[Psw.ravel(),I.ravel()]; co,res,*_=np.linalg.lstsq(A,H.ravel(),rcond=None); print("81X-44X^2-16X^3 = %.4f swap + %.4f, resid"%tuple(co),res)
# symplectic K: J from singlet
J=np.zeros((4,4))
for i,mm in enumerate(m):
    J[i,3-i]=(-1)**(s-mm)
K=np.outer(J.ravel(),J.ravel()); print("K=4P0:",np.allclose(K/np.trace(K)*1, P(0)) , np.trace(K))
K=4*P(0)
def R(u): return u*(u+3)*I+(u+3)*Psw-u*K
def emb(M,i,j):
    # 3 sites, M on sites i,j
    out=np.zeros((64,64))
    for idx in itertools.product(range(4),repeat=3):
        for jdx in itertools.product(range(4),repeat=3):
            if all(idx[k]==jdx[k] for k in range(3) if k not in (i,j)):
                out[np.ravel_multi_index(idx,(4,)*3),np.ravel_multi_index(jdx,(4,)*3)]=M[idx[i]*4+idx[j],jdx[i]*4+jdx[j]]
    return out
u,v=0.37,0.81
lhs=emb(R(u-v),0,1)@emb(R(u),0,2)@emb(R(v),1,2); rhs=emb(R(v),1,2)@emb(R(u),0,2)@emb(R(u-v),0,1)
print("YBE sp(4), K sign -:",np.abs(lhs-rhs).max())
h=Psw+K/3
co,res,*_=np.linalg.lstsq(np.c_[P(0).ravel(),P(2).ravel(),I.ravel()],h.ravel(),rcond=None);print("h=P+K/3 = %.4f P0 + %.4f P2 + %.4f"%tuple(co),res)
# in powers of X
co,res,*_=np.linalg.lstsq(np.c_[X.ravel(),(X@X).ravel(),(X@X@X).ravel(),I.ravel()],h.ravel(),rcond=None);print("h in X,X2,X3,1:",co,res)
for S in range(4):
    co,res,*_=np.linalg.lstsq(np.c_[X.ravel(),(X@X).ravel(),(X@X@X).ravel(),I.ravel()],P(S).ravel(),rcond=None);print("P%d ="%S,np.round(co*1,6))
# TB: integrable spin-3/2 (Takhtajan-Babujian) not checked here
HTB=P(1)+1.5*P(2)+(11/6)*P(3)
co,res,*_=np.linalg.lstsq(np.c_[X.ravel(),(X@X).ravel(),(X@X@X).ravel(),I.ravel()],HTB.ravel(),rcond=None);print("TB:",co, co/co[0])
co,res,*_=np.linalg.lstsq(np.c_[X.ravel(),(X@X).ravel(),(X@X@X).ravel(),I.ravel()],Psw.ravel(),rcond=None);print("swap:",co, co/co[0])
