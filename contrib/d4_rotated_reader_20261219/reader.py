"""Local matrices for a pinned four-letter reader. Use x,x- and e,f order."""
import numpy as np

I=np.eye(2)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
kron=np.kron
D=np.array([[1,1],[1,-1]])/np.sqrt(2.)
C=np.array([[-2+1j,2],[2,2+1j]])/3
pair=kron(C,D)
rot=lambda A:C.conj().T@A@C
# DC written carrier first internally in all 4 by 4 blocks.
hop=np.block([[-3*Z,1j*(5*Y-2*X)],[5*X+2*Y,-3*I]])
R=pair.conj().T@hop@pair
u=R[0,:].conj()
v=R[:,2].copy()
cd=kron(-rot(X),Z)
dc=kron(2*rot(Y),Z)
cwords=["e0","e1","f0","f1"]
dwords=[s[::-1] for s in cwords]


def bond(U,N,M,m=220,a=None):
    if a is None:
        a={"f0":1}
    words=[p+q for p in "01ef" for q in "01ef"]
    ix={s:i for i,s in enumerate(words)}
    H=np.zeros((16,16),complex)
    def row(p,square,gain):
        j=ix[p]
        w=np.zeros(16,complex)
        for key,val in square.items():
            w[ix[key]]=val
        H[:,j]+=gain*w
        H[j,:]+=gain*w.conj()
        H[:,:]+=np.outer(w,w.conj())
    for p in ("ee","ff"):
        H[ix[p],ix[p]]=U
    H[ix["fe"],ix["fe"]]=N
    H[ix["ef"],ix["ef"]]=16/9-2*m
    row("ff",dict(zip(cwords,np.sqrt(M)*u)),np.sqrt(U))
    row("ee",dict(zip(dwords,np.sqrt(M)*v)),np.sqrt(U))
    row("fe",a,np.sqrt(N))
    idx=[ix[w] for w in cwords+dwords]
    H[np.ix_(idx,idx)]+=np.block([[cd,R.conj().T],[R,dc]])
    return words,H  # plus m for each carrier site


if __name__=="__main__":
    assert np.allclose(C.conj().T@C,I)
    assert abs(R[0,2])<1.e-14
    assert np.allclose(cd[2,2],-8/9) and np.allclose(dc[0,0],-8/9)
    gate=np.block([[Z,np.zeros((2,2))],[np.zeros((2,2)),I]])
    assert np.allclose(gate@hop,-3*np.eye(4)+kron(X,5*X+2*Y))
    assert np.allclose(gate@kron(2*Y,X)@gate,2*kron(X,Y))
    np.set_printoptions(precision=5,suppress=True)
    print("R, outputs in carrier-first convention")
    print(R)
    print("singular values",np.linalg.svd(R,compute_uv=False))
    labels,H=bond(101,37,7)
    assert np.allclose(H,H.conj().T)
    nonzero=abs(H)>1.e-11
    print("bond diagonal",np.count_nonzero(np.diag(nonzero)))
    print("reversible pairs",np.count_nonzero(np.triu(nonzero,1)))
