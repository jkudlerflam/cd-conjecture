import sys, numpy as np, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, "/home/user/cd-conjecture/contrib/c_numerics_20261211/pipeline")
import cfit as cf
kF=[0.2,0.25,2.5]
bl, v = cf.poly_band_blocks(kF)
k=np.linspace(-np.pi,np.pi,200001)
eps=sum((bl[r] if r==0 else 2*bl[r]*np.cos(r*k)) for r in bl)
ref=np.prod([np.cos(k)-np.cos(q) for q in kF],axis=0)
print("max|eps-ref|",abs(eps-ref).max())
zs=k[:-1][np.sign(eps[:-1])!=np.sign(eps[1:])]; print("zeros",zs)
dv=np.gradient(ref,k); print("v num", [abs(dv[np.argmin(abs(k-q))]) for q in kF], "v cfit", v)
for kFs in ([0.4,1.2,2.5],[0.2,0.25,2.5]):
  bl,v=cf.poly_band_blocks(kFs)
  for L in (128,256,512):
    h=cf.ff_hopping_matrix(L,bl,"open"); C=cf.ff_ground_correlation(h,0.0); x=np.arange(1,L); S=cf.ff_profile(C,1,x)
    e=cf.c_open(S,L,x)
    osc=cf.detect_osc_freqs(S,x,cf.chord_open(x,L),6.0)
    print(kFs,L,e, "detected q",np.round(osc,3),"true 2kF",np.round([2*q%(2*np.pi) for q in kFs],3))
    for r in e.details: print("   ",r['window'],r['method'],round(r['c'],3))
