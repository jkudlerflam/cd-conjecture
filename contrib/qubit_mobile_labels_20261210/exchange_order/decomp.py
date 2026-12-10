import numpy as np, sys
from micro import default_jets
from effective import heff
q=int(sys.argv[1]); L=int(sys.argv[2]); m=4 if q==1 else 3
w,h,A,B,info=heff(L,default_jets(q),8,check_quadratic=False)
pos={int(s):i for i,s in enumerate(w)}
x=pos[1|1<<5]; y=pos[(1<<1)|(1<<8)] if q==1 else pos[(1<<2)|(1<<9)]
print('h8',h[2][y,x],'A8 static',A[2][y,x],'metric b2 elt',B[2][y,x],'-(b2K6+K6b2)/2',-(B[2]@A[0]+A[0]@B[2])[y,x]/2)
b2=B[2]; nn=np.array([bin(int(s)).count('1') for s in w])
off=b2-np.diag(np.diag(b2)); print('metric offdiag max',np.abs(off).max())
i0=pos[0]; i1=pos[1]
print('vacuum h8',h[2][i0,i0].real,' N=1 diag h8',h[2][i1,i1].real,' diff',(h[2][i1,i1]-h[2][i0,i0]).real)
print('vac h6',h[0][i0,i0].real,'N1 diag h6',h[0][i1,i1].real)
