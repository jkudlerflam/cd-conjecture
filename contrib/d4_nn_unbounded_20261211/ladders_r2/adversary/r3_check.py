import sys,numpy as np; sys.path.insert(0,'.')
from effc import ground
t=128/3
for tau,Vm in ((0.3,-1.5),(0.6,-2.5)):
  p=dict(tau=tau*t,W=10*t,Vm=Vm*t)
  for L,N,conts in [(36,4,[(0,0,4),(0,2,2),(1,1,2),(0,1,3)]),(36,3,[(0,0,3),(0,1,2),(1,1,1)]),(24,6,[(0,0,6),(0,3,3),(2,2,2),(1,2,3)]),(30,6,[(0,0,6),(0,3,3),(2,2,2)])]:
    out=[f'{"".join(map(str,c))}:{(ground(L,3,c,p)[0]+N*tau*t)/t:+.4f}' for c in conts]
    print(f'tau={tau} Vm={Vm} L={L} N={N} '+' '.join(out),flush=True)
