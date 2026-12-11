import sys, numpy as np, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, "/home/user/cd-conjecture/contrib/c_numerics_20261211/pipeline")
import cfit as cf
ell=np.array([8,16,32,64,128,256])
for iv,ct,tag in [([(-np.pi/2,np.pi/2)],1,"XX half"),([(-0.3,0.3)],1,"kF=0.3"),([(-0.25,-0.2),(0.2,0.25),(2.5,np.pi),(-np.pi,-2.5)],3,"3 pairs, two close (dk=.05)")]:
    S=np.array([cf.ff_infinite_block(iv,l) for l in ell]); e=cf.c_block_infinite(S,ell)
    print(f"block_infinite {tag:28s} {e} true={ct}  local slopes={np.round(cf.local_slope(S,ell)[1],3)}")
# doubling, open, incommensurate filling
for kF in (np.pi/2, 0.3*np.pi, 1.0):
    out=[]
    for L in (64,128,256,512):
        r=[]
        for LL in (L, L//2):
            h=cf.ff_hopping_matrix(LL,{1:-1.0},"open"); C=cf.ff_ground_correlation(h,-2*np.cos(kF))
            x=np.arange(1,LL); r.append((x,cf.ff_profile(C,1,x)))
        (xL,SL),(xh,Sh)=r
        out.append((L, round(cf.c_doubling(SL[L//2-1],Sh[L//4-1]),3), round(cf.c_doubling_avg(SL,xL,L,Sh,xh),3)))
    print("doubling kF=%.3f"%kF, out)
