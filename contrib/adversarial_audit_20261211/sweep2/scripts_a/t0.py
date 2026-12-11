import sys; sys.dont_write_bytecode=True
from load import *
import time
mp.mp.dps=60
m=get("wall3"); T,M=mats(m)
print(T); print(M[0,0])
t=time.time()
for j in range(200):
    k=mp.mpf(j)/100
    E,Q=mp.eighe(T*mp.expj(k)+M+T.T*mp.expj(-k))
print((time.time()-t)/200)
for k in [0.1,0.5,0.8,1.2,1.5707963,2.0,2.5,3.0]:
    E,Q=mp.eighe(T*mp.expj(k)+M+T.T*mp.expj(-k)); print(k,[mp.nstr(e,5) for e in E])
