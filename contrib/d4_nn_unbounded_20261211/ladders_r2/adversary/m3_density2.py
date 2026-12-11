import sys,time,numpy as np; sys.path.insert(0,'.')
from effc import ground, basis
t=128/3
for V in (-2.1,-2.3):
  p3=dict(tau=t,W=10*t,Vp=V*t,Vm=V*t,X=-2*t)
  for L,N,conts in [(24,6,[(0,0,6),(0,3,3),(2,2,2),(1,2,3)]),(24,8,[(0,0,8),(0,4,4),(2,3,3),(1,3,4)]),(30,6,[(0,0,6),(0,3,3),(2,2,2),(1,2,3)])]:
    out=[]
    for c in conts:
        e=ground(L,3,c,p3)[0]; out.append(f'{"".join(map(str,c))}:{(e+N*t)/t:+.3f}')
    print(f'V={V} L={L} N={N} '+' '.join(out),flush=True)
