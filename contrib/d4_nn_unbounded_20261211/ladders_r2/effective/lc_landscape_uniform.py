import sys; pass
from labelchain import *
for m,N in ((3,9),(4,8),(3,12)):
  for x in (-1.2,-0.9,-0.5,0.0,0.5,0.9,1.0,1.5):
    A=np.zeros(m); A[0]=x; G=-np.ones(m); G[0]=0
    ls=landscape(N,A,G)
    print(m,N,'x',x,' '.join('%s:%.4f'%(''.join(map(str,c)),e) for c,e in ls[:5]),flush=True)
