import numpy as np, sys, json, time, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0,'/tmp/audit/sweep3/c')
import ed
from tenpy.networks.site import SpinSite
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingMPOModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
lam=[float(x) for x in sys.argv[1].split(',')]; L=int(sys.argv[2]); chi=int(sys.argv[3])
h=ed.bond_lam(lam); h=h-np.trace(h)/16*np.eye(16)
site=SpinSite(1.5,conserve='Sz')
# tenpy basis order for SpinSite: m=-3/2..3/2 ; ed basis m=3/2..-3/2 -> reverse
perm=[3,2,1,0]
hb=h.reshape(4,4,4,4)[np.ix_(perm,perm,perm,perm)]
for a in range(4):
    for c in range(4):
        E=np.zeros((4,4)); E[a,c]=1; site.add_op('E%d%d'%(a,c),E)
class M(CouplingMPOModel):
    def init_sites(self,p): return site
    def init_lattice(self,p): return Chain(L,site,bc='open',bc_MPS='finite')
    def init_terms(self,p):
        for a in range(4):
          for b in range(4):
            for c in range(4):
              for d in range(4):
                v=hb[a,b,c,d]
                if abs(v)>1e-12: self.add_coupling(v,0,'E%d%d'%(a,c),0,'E%d%d'%(b,d),1)
m=M({})
init=(['up','down','0.5','-0.5'] if False else None)
st=[]
for i in range(L): st.append([0,3,1,2][i%4])  # m=-3/2,3/2,-1/2,1/2  Sz=0
psi=MPS.from_product_state(m.lat.mps_sites(),st,bc='finite')
t=time.time()
info=dmrg.run(psi,m,{'mixer':True,'max_E_err':1e-10,'trunc_params':{'chi_max':chi,'svd_min':1e-10},'max_sweeps':30,'min_sweeps':6})
S=psi.entanglement_entropy()
print(json.dumps(dict(lam=lam,L=L,chi=chi,E=float(info[0]) if not isinstance(info,dict) else float(info['E']),S=list(map(float,S)),chimax=int(max(psi.chi)),t=time.time()-t)),flush=True)
