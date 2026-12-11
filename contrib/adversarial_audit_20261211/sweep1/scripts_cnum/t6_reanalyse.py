import sys, numpy as np, json
sys.path.insert(0, "/home/user/cd-conjecture/contrib/d4_nn_unbounded_20261211/numerics/tools")
from edscan import reanalyse
D="/home/user/cd-conjecture/contrib/d4_nn_unbounded_20261211/numerics/data/ed/"
for m, A_true, c_true, vs in [("two_xx",4.0,2,(2,2)),("two_xx_v03",2.6,2,(2,0.6)),("xx_spec",2.0,1,(2,)),("ladder",0,0,())]:
    print("=====",m,"true sum c v =",A_true,"c =",c_true,"velocities",vs)
    for per,Ls in [(1,None),(2,[6,8,10]),(4,[6,10])]:
        res,spec=reanalyse(D+m+".json",period=per,Ls=Ls)
        for L in sorted(res):
            r=res[L]
            print(f"  period={per} L={L} k0={r['k0']} Q0={r['Q0']} deg={r['deg']} v={r['v']:.4f} cv={r.get('cv',np.nan):.4f} c_cas={r.get('c_cas',np.nan):.4f} pair={r.get('pair')}")
