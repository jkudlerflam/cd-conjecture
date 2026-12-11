"""Q4: under the minimal admissibility constraints (S1=0, P2 rows of S2=0, K3=0, K4 vacuum+one-body block=0),
what order-4 structures can first-order jet changes produce on P2 besides the gap-g pair penalty?"""
import sys; sys.path.insert(0,'/tmp/audit/order4')
exec(open('/tmp/audit/order4/lin.py').read().split('# K4 structure per parameter')[0])
low=np.flatnonzero(NN<=1)
def cvec(i):
    dS1,dS2,dK3,dK4=D[i]
    v=np.concatenate([dS1.ravel(),dS2.ravel(),dK3.ravel(),dK4[np.ix_(low,np.arange(len(W2)))].ravel()])
    return np.concatenate([v.real,v.imag])
C=np.stack([cvec(i) for i in range(len(names))],1)
U,s,Vt=np.linalg.svd(C,full_matrices=False); r=(s>1e-6*s[0]).sum(); null=Vt[r:].T
print('q',q,'minimal-constraint null dim',null.shape[1])
imgs=np.stack([sum(null[i,j]*D[i][3] for i in range(len(names))).ravel() for j in range(null.shape[1])],1)
u=np.diag(NP/np.linalg.norm(NP)).ravel().astype(complex)
perp=imgs-np.outer(u,u.conj()@imgs)
sv=np.linalg.svd(np.vstack([perp.real,perp.imag]),compute_uv=False)
print('rank of K4 image beyond pair-g penalty:',(sv>1e-6*max(sv[0],1)).sum(),'sv',np.round(sv[:8],4))
# classify one example direction
j=np.argmax(np.linalg.norm(perp,axis=0)); M=perp[:,j].reshape(len(W2),len(W2))
dg=np.diag(M).real; off=np.abs(M-np.diag(np.diag(M))).max()
print('example: offdiag max',round(off,4),' diag by N:',{int(n):np.round(np.unique(np.round(dg[NN==n],4)),4).tolist() for n in np.unique(NN)})
for i,w in enumerate(W2):
    if NN[i]==2 and w&1: 
        j2=[k for k in range(1,L) if w>>k&1][0]; print('   N=2 dist',min(j2,L-j2),'diag',round(dg[i],4))
