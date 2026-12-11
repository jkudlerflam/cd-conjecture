import numpy as np, sys, json
from tenpy.networks.site import FermionSite
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingMPOModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
class Toy(CouplingMPOModel):
    def init_sites(self, p): return FermionSite(conserve='N')
    def init_lattice(self, p):
        return Chain(p.get('L',8), self.init_sites(p), bc='periodic', bc_MPS='infinite')
    def init_terms(self, p):
        phi=p.get('phi',0.); V=p.get('V',0.)
        self.add_coupling(-1.0,0,'Cd',0,'C',1,plus_hc=True)
        self.add_coupling(np.exp(-1j*phi),0,'Cd',0,'C',2,plus_hc=True)
        self.add_coupling(V,0,'N',0,'N',1)
phi=float(sys.argv[1]); V=float(sys.argv[2]); pat=sys.argv[3]
M=Toy(dict(L=8,phi=phi,V=V))
init=[int(c) for c in pat]
psi=MPS.from_product_state(M.lat.mps_sites(),init,bc='infinite')
out=[]
for i,chi in enumerate([32,64,96,128]):
    pars=dict(trunc_params=dict(chi_max=chi,svd_min=1e-10),max_E_err=1e-10,max_S_err=1e-6,max_sweeps=60,
              mixer=(i==0),combine=True)
    info=dmrg.run(psi,M,pars)
    E=info['E']
    xi=psi.correlation_length(charge_sector=0); xi1=psi.correlation_length(charge_sector=[1])
    S=np.mean(psi.entanglement_entropy())
    out.append((chi,E,xi,xi1,S)); print(pat,phi,V,chi,repr(E),round(xi,2),round(xi1,2),round(S,4),flush=True)
