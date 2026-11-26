"""Anomalous (pair) order and long-distance correlators of a uniform MPS saved by the C177 code.
usage: python anom.py state.npz ..."""
import sys,numpy as np
sp=np.array([[0,1],[0,0]],complex); sm=sp.T.copy()
def load(fn):
    z=np.load(fn); n=int(z['n']); AL=[z['AL%d'%k] for k in range(n)]; C=[z['C%d'%k] for k in range(n)]
    return n,AL,C
def main(fn):
    n,AL,C=load(fn); I=np.eye(2,dtype=complex)
    def ex(ops,start):
        E=np.eye(AL[start%n].shape[0],dtype=complex)
        for k,O in enumerate(ops):
            A=AL[(start+k)%n]; X=np.tensordot(E,A,([1],[0])); X=np.einsum('ts,asb->atb',O,X); E=np.tensordot(A.conj(),X,([0,1],[0,1]))
        c=C[(start+len(ops))%n]; R=c@c.conj().T        # ket-bra density on the right bond: R[b,b'] = sum c[b,x] conj c[b',x]
        return np.sum(E*R.T)/np.trace(R)              # E[b',b], R[b,b']
    nn=[ex([np.diag([0,1.]).astype(complex)],s).real for s in range(n)]
    v={d:[ex([sp]+[I]*(d-1)+[sp],s) for s in range(n)] for d in (1,2,3)}
    out='n=%s'%np.round(nn,5)
    for d in (1,2,3):
        u=(v[d][0]+v[d][1])/2; b=(v[d][0]-v[d][1])/2
        out+=' | d=%d uniform=%.3e staggered=%.4e'%(d,abs(u),abs(b))
    # long-distance |<b b>|/|<b+ b>| (anomalous / normal), smoothed by max over a window
    rs=[];an=[];no=[]
    E1=None
    def row(O1):
        A=AL[0]; X=np.tensordot(np.eye(A.shape[0],dtype=complex),A,([1],[0])); X=np.einsum('ts,asb->atb',O1,X); return np.tensordot(A.conj(),X,([0,1],[0,1]))
    Ea=row(sp); En=row(sm)
    for r in range(1,600):
        A=AL[r%n]
        Xa=np.tensordot(Ea,A,([1],[0])); Xn=np.tensordot(En,A,([1],[0]))
        c=C[(r+1)%n]; R=c@c.conj().T; tr=np.trace(R)
        def cl(X): 
            E=np.tensordot(A.conj(),np.einsum('ts,asb->atb',sp,X),([0,1],[0,1])); return np.sum(E*R.T)/tr
        an.append(cl(Xa)); no.append(cl(Xn)); rs.append(r)
        Ea=np.tensordot(A.conj(),Xa,([0,1],[0,1])); En=np.tensordot(A.conj(),Xn,([0,1],[0,1]))
    an=np.array(an);no=np.array(no)
    for r0 in (8,16,32,64,128,256,512):
        s=slice(r0-4,r0+4); out+='\n   r=%d: |<bb>|=%.3e |<b+b>|=%.3e ratio=%.3f'%(r0,np.sqrt(np.mean(abs(an[s])**2)),np.sqrt(np.mean(abs(no[s])**2)),np.sqrt(np.mean(abs(an[s])**2)/np.mean(abs(no[s])**2)))
    print(fn,out)
for f in sys.argv[1:]: main(f)
