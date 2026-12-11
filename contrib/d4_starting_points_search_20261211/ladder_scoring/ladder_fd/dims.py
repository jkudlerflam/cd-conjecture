import sys; from common import *
name=sys.argv[1]
for L,N,c in json.loads(sys.argv[2]):
    M,t=model(name,L); t0=time.time()
    A,B,per=M.basis(tuple(c),0); print(L,N,c,'dim k0',len(A),'%.1fs'%(time.time()-t0),flush=True)
