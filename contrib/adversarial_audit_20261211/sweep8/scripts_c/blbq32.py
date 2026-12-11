import numpy as np, sys
sys.argv=['x','8']
exec(open('/tmp/audit/sweep8/c/pauli_ring.py').read().split("L=int(sys.argv[1])")[0])
import scipy.sparse.linalg as sla
L=8
for th in np.linspace(0,2*np.pi,16,endpoint=False):
    h=np.cos(th)*X+np.sin(th)*(X@X)
    H=ham(h,L); w,v=sla.eigsh(H,k=2,which='SA'); o=np.argsort(w); psi=v[:,o[0]]
    ells=np.arange(1,L//2+1); Se=np.array([ent(psi,L,l) for l in ells])
    x=np.log(L/np.pi*np.sin(np.pi*ells/L)); sel=ells>=2
    print(round(th/np.pi,3),'pi', 'gap',round(w[o[1]]-w[o[0]],4),'c_chord',round(3*np.polyfit(x[sel],Se[sel],1)[0],3))
