"""M1 attack: m=3 mixing point at finite density. Sector ground energies (units of t, +N tau shift) at N=6,8."""
import sys,time,numpy as np; sys.path.insert(0,'.')
from effc import ground, basis
t=128/3
V=float(sys.argv[1]) if len(sys.argv)>1 else -2.2
p3=dict(tau=t,W=10*t,Vp=V*t,Vm=V*t,X=-2*t)
for L,N,conts in [(24,6,[(0,0,6),(0,3,3),(2,2,2),(1,2,3),(0,2,4),(0,1,5)]),
                  (24,8,[(0,0,8),(0,4,4),(2,3,3),(1,3,4),(0,2,6)]),
                  (36,6,[(0,0,6),(0,3,3),(2,2,2),(1,2,3)])]:
    for c in conts:
        t0=time.time()
        A,B=basis(L,3,c)
        if len(A)>2_500_000: print(L,N,c,'dim',len(A),'skip');continue
        e=ground(L,3,c,p3)[0]
        print(f'V={V} L={L} N={N} {c} dim={len(A)} E/t={(e+N*t)/t:+.4f} ({time.time()-t0:.0f}s)',flush=True)
