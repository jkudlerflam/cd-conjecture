import itertools, numpy as np, sys
def H(m,L,x,sG,periodic):
    sts=list(itertools.product(range(m),repeat=L)); idx={s:i for i,s in enumerate(sts)}
    n=len(sts); M=np.zeros((n,n))
    bonds=[(i,i+1) for i in range(L-1)]+([(L-1,0)] if periodic else [])
    for i,s in enumerate(sts):
        for a,b in bonds:
            if s[a]==s[b]: M[i,i]+=x
            else:
                t=list(s); t[a],t[b]=t[b],t[a]; M[idx[tuple(t)],i]+=sG
    return M
for m,L in [(3,6),(4,5)]:
  for per in (False,True):
    for x in (-0.5,0.5,2):
      e1=np.linalg.eigvalsh(H(m,L,x,1,per)); e2=np.linalg.eigvalsh(H(m,L,x,-1,per))
      print(m,L,'ring' if per else 'open',x,'maxdiff %.2e'%np.abs(e1-e2).max(),'E0 %.6f %.6f'%(e1[0],e2[0]))
