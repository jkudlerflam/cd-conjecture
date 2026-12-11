"""E4: m=3 literal mixing point V=-2.25t (the label-chain point): N=6 sector energies vs L (dilution)."""
import sys,numpy as np; sys.path.insert(0,'.')
from effc import ground
t=128/3; V=-2.25
p=dict(tau=t,W=10*t,Vp=V*t,Vm=V*t,X=-2*t)
for L in [int(a) for a in sys.argv[1:]]:
    out=[(c,(ground(L,3,c,p)[0]+6*t)/t) for c in ((0,0,6),(0,3,3),(1,2,3),(2,2,2))]
    print(f'L={L} N=6 V={V} '+' '.join(f'{"".join(map(str,c))}:{e:+.4f}' for c,e in out),flush=True)
