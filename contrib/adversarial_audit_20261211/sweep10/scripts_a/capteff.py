import numpy as np, sys
sys.path.insert(0,'/tmp/audit/sweep10/a')
from capmsg import comp, nbrs
def teff(k,mu,L):
    w='0'*2+'C'+'D'*k+'C'+'0'*(L-4-k)
    S=sorted(comp(w));ix={s:i for i,s in enumerate(S)};n=len(S)
    H=np.zeros((n,n))
    for s in S:
        H[ix[s],ix[s]]=mu*s.count('X')
        for y in nbrs(s): H[ix[s],ix[y]]=-1.0
    e=np.linalg.eigvalsh(H)
    N=L-(k+2)+1  # object positions
    band=e[:N]
    c=np.cos(np.pi*np.arange(1,N+1)/(N+1))
    tf=np.polyfit(c,band,1)[0]/(-2)
    return tf*mu**(k+1), n
for mu in [8,16,32]:
    print(mu,[ (round(teff(k,mu,11+k)[0],5)) for k in range(4)])
