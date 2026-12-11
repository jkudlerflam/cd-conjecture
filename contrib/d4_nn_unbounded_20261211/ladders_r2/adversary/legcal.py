import numpy as np, itertools, sys
sys.path.insert(0,'.')
from ringed import ring_from_local
def lit_leg(L,m,r):
    q=np.tan(np.pi/m)**2; psi=np.array([q*r*r,-r,r,1.]); P=np.outer(psi,psi)
    return ring_from_local(P,2,L,2)
def eff_leg4(L):
    st=[s for s in range(2**L) if all(not((s>>x)&1 and (s>>((x+d)%L))&1) for x in range(L) for d in (1,2,3))]
    idx={s:i for i,s in enumerate(st)}; H=np.zeros((len(st),)*2)
    for i,s in enumerate(st):
        occ=[x for x in range(L) if (s>>x)&1]; e=2*len(occ)
        for x in occ:
            e+= -2*((s>>((x+4)%L))&1)+10/3*((s>>((x+5)%L))&1)+14/3*((s>>((x+6)%L))&1)
            for d in (4,-4):
                y=(x+d)%L
                if not (s>>y)&1:
                    t=s^(1<<x)^(1<<y)
                    if t in idx: H[idx[t],i]+=-1
        H[i,i]+=e
    return np.linalg.eigvalsh(H)
L=8
ee=eff_leg4(L); print('eff',np.round(ee[:12],4), len(ee))
for r in (0.1,0.05):
    e=np.linalg.eigvalsh(lit_leg(L,4,r).toarray().real)
    print(r,np.round(e[:len(ee)]/r**6,4), 'next', e[len(ee)]/r**6)
