# own iDMRG of physical-frame four-term chain (complex MPS), optional staggered-chirality pin
import sys, json, time, numpy as np
from tenpy.networks.site import SpinHalfSite
from tenpy.models.model import CouplingMPOModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
class FT(CouplingMPOModel):
    def init_sites(self, mp): return SpinHalfSite(conserve='parity')
    def init_terms(self, mp):
        d=mp['delta']; h=mp['h']; L=mp['L']
        self.add_onsite(-h,0,'Sigmaz')
        self.add_coupling(-1j,0,'Sp',0,'Sp',1); self.add_coupling(1j,0,'Sm',0,'Sm',1)
        self.add_coupling(1j*d,0,'Sp',0,'Sm',1); self.add_coupling(-1j*d,0,'Sm',0,'Sp',1)
        self.add_coupling(1.,0,'Sigmaz',0,'Sigmaz',1)
        e=mp.get('pin',0.)
        if e:
            st=np.array([(-1.)**j for j in range(L)])
            self.add_coupling(2j*e*st,0,'Sp',0,'Sm',2); self.add_coupling(-2j*e*st,0,'Sm',0,'Sp',2)
def chir(psi):
    v=[]
    for j in range(psi.L):
        a=psi.expectation_value_term([('Sp',j),('Sm',j+2)]); b=psi.expectation_value_term([('Sm',j),('Sp',j+2)])
        v.append(((-1)**j)*(2j*(a-b)).real)
    return float(np.mean(v))
d=float(sys.argv[1]); h=float(sys.argv[2]); chis=[int(x) for x in sys.argv[3].split(',')]; pin=float(sys.argv[4]); out=sys.argv[5]
M=FT(dict(L=4,bc_MPS='infinite',bc_x='periodic',delta=d,h=h))
psi=MPS.from_product_state(M.lat.mps_sites(),['up']*4,bc='infinite',dtype=complex)
if pin:
    Mp=FT(dict(L=4,bc_MPS='infinite',bc_x='periodic',delta=d,h=h,pin=pin))
    dmrg.TwoSiteDMRGEngine(psi,Mp,dict(mixer=True,max_E_err=1e-10,min_sweeps=30,max_sweeps=80,trunc_params=dict(chi_max=chis[0],svd_min=1e-13))).run()
rec=[]
for c in chis:
    eng=dmrg.TwoSiteDMRGEngine(psi,M,dict(mixer=True,mixer_params=dict(amplitude=1e-5,disable_after=30),max_E_err=1e-11,max_S_err=1e-6,min_sweeps=30,max_sweeps=150,trunc_params=dict(chi_max=c,svd_min=1e-13)))
    E,_=eng.run(); S=list(map(float,psi.entanglement_entropy()))
    xe=float(psi.correlation_length(charge_sector=[0])); xo=float(psi.correlation_length(charge_sector=[1]))
    r=dict(chi=c,E=float(E),S=S,k=chir(psi),xi_e=xe,xi_o=xo); rec.append(r); print(json.dumps(r),flush=True)
    json.dump(rec,open(out,'w'))
