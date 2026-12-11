import time, numpy as np
from med import *
t0=time.time()
for c in [(1,1,1,1),(0,1,1,2),(0,0,2,2),(0,0,0,4)]:
    e0=min(low(build(1,32,c,k),1)[0] for k in range(5))
    e=[low(build(1,32,c,k,J=0.1,J2=0.1),1)[0] for k in range(5)]
    print(c, 'J=0:',round(e0,10), 'J=J2=0.1:', np.round(e,5))
for c in [(0,3,3),(1,2,3),(2,2,2),(1,1,4)]:
    e=[low(build(3,36,c,k,J=0.25,Js=0.25,dV={8:0.})/ (128/3),1)[0] for k in range(7)]
    print(c, np.round(e,5))
print(time.time()-t0)
