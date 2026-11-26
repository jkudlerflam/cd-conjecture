import json
from mk import cfg
# V/Delta = 40 anchor at the STATUS field (C190 sym40_n316 tuned field), V/Delta = 4 anchor on its tuning condition (delta = 1/8, h = 1.7405)
for key,model,hz,mi in (('a40','fam40',-19.976047250613814,30),('a4','fam4',-1.7405,16)):
    for L in (64,128):
        for P in (0,1):
            sched=[[32,1e-3,1e-5,2,30],[64,1e-4,1e-6,2,30],[128,1e-4,1e-6,2,mi],[192,1e-5,1e-7,2,mi],[256,0.0,1e-7,2,mi],[384,0.0,1e-8,2,mi]]
            cfg('%s_L%d_P%d'%(key,L,P),model,hz,L,P,sched,dict(chi=512,res_tol=1e-8,min_sweeps=3,max_sweeps=8,tolE=1e-9*L,tolS=1e-4,maxit=mi))
