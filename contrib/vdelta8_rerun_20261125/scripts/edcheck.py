"""Independent dense check of the family bond: hand-built H (no z2dmrg code) at L = 10, both parities, against z2dmrg."""
import numpy as np, run_fam, models as Mo, z2dmrg as Z, sys
L=10; r=8.0; hz=-3.88
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Zp=np.diag([1.,-1]).astype(complex)
def op(d):
    M=np.array([[1.+0j]])
    for k in range(L): M=np.kron(M,d.get(k,np.eye(2)))
    return M
H=np.zeros((2**L,2**L),complex)
D=1/(4*r);Jz=r/4
for j in range(L-1):
    H+=0.5*(op({j:X,j+1:X})-op({j:Y,j+1:Y}))+D*(op({j:X,j+1:Y})-op({j:Y,j+1:X}))+Jz*op({j:Zp,j+1:Zp})
for j in range(L): H+=hz*op({j:Zp})
par=np.real(np.diag(op({k:Zp for k in range(L)})))
for P,sg in ((0,1),(1,-1)):
    ix=np.where(par==sg)[0]; e,v=np.linalg.eigh(H[np.ix_(ix,ix)])
    psi0=np.zeros(2**L,complex); psi0[ix]=v[:,0]
    S=[]
    for l in range(1,L):
        s=np.linalg.svd(psi0.reshape(2**l,-1),compute_uv=False)**2; s=s[s>1e-30]; S.append(-np.sum(s*np.log(s)))
    dens=[(1-np.real(np.vdot(psi0,op({k:Zp})@psi0)))/2 for k in range(L)]
    mpo,g,sh,info=Mo.candidate('fam8',L,hz,gauge='stag')
    psi=Z.random_mps(L,P,seed=3,dtype=float)
    sw=[dict(chi=32,alpha=1e-4,res_tol=1e-8,maxit=200)]*4+[dict(chi=32,alpha=0.,res_tol=1e-11,maxit=300)]*3
    psi,h=Z.dmrg(psi,mpo,sw)
    E=h[-1]['E']+mpo.const-L*sh
    print('P',P,'ED E0 %.12f gap %.2e DMRG-ED %.1e  maxdS %.1e maxdn %.1e'%(e[0],e[1]-e[0],E-e[0],np.max(abs(np.array(Z.entropies(psi))-S)),np.max(abs((1-np.array(h[-1]['Zprof']))/2-dens))))
