import sys
from mk import cfg,hz_lo
r=float(sys.argv[1]); mus=[float(x) for x in sys.argv[2].split(',')]
for me in mus:
    cfg('tune_fam%g_%g'%(r,me),'fam%g'%r,hz_lo(r,me),128,0,
        [[32,1e-3,1e-5,2,30],[64,1e-4,1e-6,2,30],[128,1e-4,1e-7,2,20]],
        dict(chi=192,res_tol=1e-7,min_sweeps=3,max_sweeps=4,tolE=1e-8,tolS=1e-3,maxit=20))
