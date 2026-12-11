import sys,numpy as np; sys.path.insert(0,'.')
from effc import ground
t=128/3
p4=dict(tau=1,W=10,Vp=-2,Vm=-2,X=2)
print('m4 L32 (2,2,0,0)',ground(32,4,(2,2,0,0),p4)[0]+4,' expect 0.8611')
p3=dict(tau=t,W=10*t,Vp=-2.2*t,Vm=-2.2*t,X=-2*t)
for c in [(0,0,4),(0,2,2),(1,1,2),(0,1,3)]:
    print('m3 L36',c,(ground(36,3,c,p3)[0]+4*t)/t,flush=True)
