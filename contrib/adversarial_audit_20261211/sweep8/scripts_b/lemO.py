import numpy as np
d,l=3,2
def shiftop(L):  # one-qubit cyclic shift, qubit k -> k+1
    D=2**L; T=np.zeros((D,D))
    for s in range(D):
        bits=[(s>>(L-1-k))&1 for k in range(L)]
        nb=[bits[(k-1)%L] for k in range(L)]
        t=int(''.join(map(str,nb)),2); T[t,s]=1
    return T
def PN(h,N):
    D=d**N; P=np.zeros((D,D),complex); hh=h.reshape(d,d,d,d)
    for k in range(N):
        k2=(k+1)%N
        for idx in np.ndindex(*([d]*N)):
            a,b=idx[k],idx[k2]
            for a2 in range(d):
                for b2 in range(d):
                    v=hh[a2,b2,a,b]
                    if v!=0:
                        j=list(idx); j[k]=a2; j[k2]=b2
                        P[np.ravel_multi_index(j,[d]*N),np.ravel_multi_index(idx,[d]*N)]+=v
    return P
rng=np.random.default_rng(7)
for trial in range(3):
    V,_=np.linalg.qr(rng.normal(size=(4,3))+1j*rng.normal(size=(4,3)))
    for N in (3,4):
        J=V
        for _ in range(N-1): J=np.kron(J,V)
        G=J.conj().T@shiftop(l*N)@J
        c=0
        for _ in range(3):
            h=rng.normal(size=(9,9))+1j*rng.normal(size=(9,9)); h=h+h.conj().T
            P=PN(h,N); c=max(c,np.linalg.norm(G@P-P@G)/(np.linalg.norm(G)*np.linalg.norm(P)))
        print('trial',trial,'N',N,'|G1|=%.3f relcomm=%.3f'%(np.linalg.norm(G),c))
# control: Lemma O must hold for an exactly compiled case: trivial l=1-like embedding? use classical 00,01,10 orthogonal? check G
V=np.zeros((4,3));V[0,0]=V[1,1]=V[2,2]=1
J=V
for _ in range(2): J=np.kron(J,V)
G=J.T@shiftop(6)@J; print('classical {00,01,10} N=3 |G1|=',np.linalg.norm(G))
