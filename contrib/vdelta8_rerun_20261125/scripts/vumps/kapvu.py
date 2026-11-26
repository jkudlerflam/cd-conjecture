"""<kap_j> = <X_j Y_{j+2} - Y_j X_{j+2}> on the two sites of the VUMPS cell, and the phase of the pair order <sp_j sp_{j+2}>
relative to time reversal.  The C177 code works in the original frame (no gauge); there T is complex conjugation combined with
the staggered rotation, so the gauge-independent statement is <kap> (T-odd)."""
import sys,numpy as np
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);I=np.eye(2,dtype=complex)
def ex(AL,C,n,ops,start):
    E=np.eye(AL[start%n].shape[0],dtype=complex)
    for k,O in enumerate(ops):
        A=AL[(start+k)%n]; Xt=np.tensordot(E,A,([1],[0])); Xt=np.einsum('ts,asb->atb',O,Xt); E=np.tensordot(A.conj(),Xt,([0,1],[0,1]))
    c=C[(start+len(ops))%n]; R=c@c.conj().T
    return np.sum(E*R.T)/np.trace(R)
for fn in sys.argv[1:]:
    z=np.load(fn); n=int(z['n']); AL=[z['AL%d'%k] for k in range(n)]; C=[z['C%d'%k] for k in range(n)]
    kap=[ex(AL,C,n,[X,I,Y],s)-ex(AL,C,n,[Y,I,X],s) for s in range(n)]
    print(fn,'chi=%d'%AL[0].shape[0],'<kap_0>=%+.4e <kap_1>=%+.4e  staggered=%.4e uniform=%.1e'%(kap[0].real,kap[1].real,abs(kap[0]-kap[1])/2,abs(kap[0]+kap[1])/2))
