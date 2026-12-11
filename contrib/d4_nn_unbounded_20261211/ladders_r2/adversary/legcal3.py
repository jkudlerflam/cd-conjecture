import numpy as np, sys
sys.path.insert(0,'.')
from legcal import lit_leg
t=128/3
def eff_leg3(L):
    bit=lambda s,x:(s>>(x%L))&1
    st=[s for s in range(2**L) if all(not(bit(s,x) and bit(s,x+d)) for x in range(L) for d in (1,2,4))]
    idx={s:i for i,s in enumerate(st)}; H=np.zeros((len(st),)*2)
    for i,s in enumerate(st):
        occ=[x for x in range(L) if bit(s,x)]; e=2*t*len(occ)
        for x in occ:
            e+=-2*t*bit(s,x+3)+8*bit(s,x+8)*(1-bit(s,x+3))*(1-bit(s,x+5))
            for d in (3,-3):
                y=(x+d)%L
                if not bit(s,y):
                    u=s^(1<<x)^(1<<y)
                    if u in idx: H[idx[u],i]+=-t
        H[i,i]+=e
    return np.linalg.eigvalsh(H)
for L in (12,15):
    ee=eff_leg3(L); print(L,'eff',len(ee),np.round(ee[:20],3))
    for r in (0.06,0.03):
        e=np.linalg.eigvalsh(lit_leg(L,3,r).toarray().real)
        print(' r',r,np.round(e[:len(ee)]/r**6,3)[:20],'maxdiff',np.abs(e[:len(ee)]/r**6-ee).max(),'next',e[len(ee)]/r**6)
