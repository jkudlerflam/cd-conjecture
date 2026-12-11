import sys, json, numpy as np
sys.path.insert(0,'/home/user/cd-conjecture/contrib/d8_fragility_20261211/rg')
from fragility import FermiSet
F=json.load(open('F_model_coef_n2.json')); G=np.load('G_model_coef_n2.npy')
U=np.array([[complex(*z) for z in r] for r in F['U']])
for Lam in [0.1,0.3,1.0,0.03]:
    fs=FermiSet(F['k'],F['v'],u=U,Lambda=Lam,snap=1e-14)
    Gr=np.where(fs.mis<Lam,G,0)
    C=np.abs(fs.dimless(Gr)).max()
    lmax=np.log(Lam/fs.mis[(fs.mis>0)&(fs.mis<Lam)].min())+1
    tc=np.sqrt(fs.critical_scale(Gr,lmax,1.0,lo=1e-3/C,hi=1e3/C,iters=30))
    print("Lambda",Lam,"C",C,"lstar",lmax-1,"t_c",tc, " naive 1/sqrt(C*lstar)",1/np.sqrt(C*(lmax-1)))
    # exact resonance counterfactual: set mismatches to 0
    if Lam==0.1:
        fs.mis[:]=np.where(fs.mis<1e-3,0,fs.mis); fs.switch=np.array([])
        r=fs.flow(1e-6*Gr,1e9,1.0); print(" chi->0 counterfactual s*",r['l_end']*1e-6*C)
