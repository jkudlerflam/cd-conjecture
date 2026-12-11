import sys, json, numpy as np
sys.path.insert(0,'/home/user/cd-conjecture/contrib/d8_fragility_20261211/rg')
from fragility import FermiSet
F=json.load(open('F_model_wall_n2.json')); G=np.load('G_model_wall_n2.npy')
U=np.array([[complex(*z) for z in r] for r in F['U']])
fs=FermiSet(F['k'],F['v'],u=U,Lambda=0.1,snap=1e-12)
v=abs(np.array(F['v'])).mean()
# keep only exactly resonant entries (drop the 1.9e-8 umklapp)
Gr=np.where(fs.mis<1e-12,G,0)
lam=1e-12
b=fs.beta(lam*Gr,np.ones_like(fs.mis))
# Cooper entry L0R3<-L1R2 = [0,3,1,2]
P=lam*Gr[0,3,1,2]; dP=b[0,3,1,2]
gR3L0=Gr[3,0,3,0].real; gR2L1=Gr[2,1,2,1].real; gR3L1=Gr[3,1,3,1].real; gR2L0=Gr[2,0,2,0].real
dDelta=(gR3L0+gR2L1-gR3L1-gR2L0)/(2*np.pi*v)
print("beta_P/P per unit lam =",(dP/P).real/lam, " -dDelta(bosonization, mine) =",-dDelta)
print("P^2 term: dD-like rate; forward Gam flow d g_{30}/dl per lam^2:", (b[3,0,3,0]/lam**2).real, "P^2/(pi*2v)=",(Gr[0,3,1,2]**2/(2*np.pi*2*v)).real)
# full flow from t: s* = l*C t^2
C=np.abs(fs.dimless(Gr)).max()
for t in [1e-4,3e-5,1e-5]:
    r=fs.flow(t*t*Gr, 1e9, 1.0)
    print(t, r['reason'], r['l_end'], r['l_end']*C*t*t)
# what if Cooper amplitude removed: does anything run away?
G2=Gr.copy()
for idx in [(0,3,1,2),(3,0,1,2),(0,3,2,1),(3,0,2,1),(1,2,0,3),(2,1,0,3),(1,2,3,0),(2,1,3,0)]: G2[idx]=0
r=fs.flow(1e-5**2*G2,1e5,1.0); print("no-Cooper:",r['reason'],r['gmax'])
