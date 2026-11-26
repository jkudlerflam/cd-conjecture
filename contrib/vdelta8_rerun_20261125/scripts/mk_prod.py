"""production configs: python mk_prod.py <key> <model> <hz> <Ls>"""
import sys
from mk import cfg
key,model,hz,Ls=sys.argv[1],sys.argv[2],float(sys.argv[3]),[int(x) for x in sys.argv[4].split(',')]
chimax=int(sys.argv[5]) if len(sys.argv)>5 else 768
for L in Ls:
    for P in (0,1):
        full=[[32,1e-3,1e-5,2,20],[64,1e-4,1e-6,2,20],[128,1e-4,1e-6,2,16],[192,1e-5,1e-7,2,14],
              [256,0.0,1e-7,3,14],[384,0.0,1e-7,3,14],[512,0.0,1e-8,3,14],[768,0.0,1e-8,3,16],[1024,0.0,1e-8,3,16]]
        sched=[r for r in full if r[0]<chimax]
        cfg('%s_L%d_P%d'%(key,L,P),model,hz,L,P,sched,
            dict(chi=chimax,res_tol=1e-8,min_sweeps=3,max_sweeps=8,tolE=1e-9*abs(L),tolS=1e-4,maxit=16))
