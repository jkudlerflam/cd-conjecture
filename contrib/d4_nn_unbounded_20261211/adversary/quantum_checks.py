"""Independent checks of constructions_quantum:
 (1) literal ladder bond rebuilt from the README formula with Kronecker products (qubit order A_x,B_x,A_y,B_y)
     and compared with candidates/quantum_residue_ladder.py (input only, its bond() is called as data);
 (2) open-chain kernel dimensions of H0 = sum e_i for O(4) (psi = sum |aa>) and Sp(4) singlet, L = 2..6."""
import numpy as np, sys, importlib.util
spec=importlib.util.spec_from_file_location('qrl','../candidates/quantum_residue_ladder.py'); qrl=importlib.util.module_from_spec(spec); spec.loader.exec_module(qrl)
I=np.eye(2); sp=np.array([[0,0],[1,0]]); sm=sp.T; n=np.diag([0,1])   # basis |0>,|1>; sp=|1><0|
def kron(*a):
    out=np.array([[1.0]])
    for x in a: out=np.kron(out,x)
    return out
def mine(m=4,r=0.3,tau=1.3,mu=0.5,W=0.0):
    q=np.tan(np.pi/m)**2; psi=np.array([q*r*r,-r,r,1.0]); P=np.outer(psi,psi)  # on |n_x n_y>
    # embed leg A on qubits (0,2) and leg B on (1,3) of (A_x,B_x,A_y,B_y) via permutation of kron(P, I4)
    def embed(M,pos):
        full=np.kron(M,np.eye(4)).reshape([2]*8)   # axes: out(p0,p1,o0,o1), in(p0,p1,o0,o1)
        order=[pos[0],pos[1]]+[k for k in range(4) if k not in pos]
        inv=np.argsort(order)
        full=full.transpose(list(inv)+[4+i for i in inv])
        return full.reshape(16,16)
    h=embed(P,(0,2))+embed(P,(1,3))
    o=r**6*(tau*(kron(sp,sm)+kron(sm,sp))-mu*(kron(n,I)+kron(I,n))+W*kron(n,n))
    h+=0.5*(np.kron(o,np.eye(4))+np.kron(np.eye(4),o))
    return h
for args in [dict(),dict(m=3,r=0.2,tau=0.7,mu=-0.3,W=1.1)]:
    a=mine(**args); b=qrl.bond(**args)
    print("ladder bond max diff",np.abs(a-b).max(),"hermitian",np.allclose(b,b.conj().T))
# TL kernels
def ker_dims(psi,Ls):
    e=np.outer(psi,psi.conj()); out=[]
    for L in Ls:
        Nst=4**L; H=np.zeros((Nst,Nst))
        for i in range(L-1):
            H+=np.kron(np.kron(np.eye(4**i),e),np.eye(4**(L-i-2)))
        w=np.linalg.eigvalsh(H); out.append(int((np.abs(w)<1e-9).sum()))
    return out
psiO=np.zeros(16); 
for a in range(4): psiO[5*a]=1
J=np.zeros((4,4)); J[0,1]=1;J[1,0]=-1;J[2,3]=1;J[3,2]=-1
print("O(4) kernels L=2..6",ker_dims(psiO,[2,3,4,5,6]))
print("Sp(4) kernels L=2..6",ker_dims(J.ravel(),[2,3,4,5,6]))
