"""Nested order-6 Schur P->P2->P4 with one-body counterterms fitted at orders 2..5 on N<=1 (auditor code).
Reports K6 on P4: N=1 hop amplitudes by range, and max two-body correlated / N-changing deviations."""
import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep4/b')
from k4gen import schurP, addj, popc, gaps
from eff4 import series_schur
def levels(L,J,order):
    P,S=schurP(L,J,order)
    st_all=[int(x) for x in P]
    P2=np.array([i for i,s in enumerate(st_all) if all(g>=3 for g in gaps(s,L))])
    R=np.setdiff1d(np.arange(len(P)),P2); o=np.concatenate([P2,R])
    K=series_schur([S[k][np.ix_(o,o)] for k in range(2,order+1)],np.arange(len(P2)))  # K[j]=order j+2
    return P,S,[st_all[i] for i in P2],K
def fit(L,st,M,J,k):
    ix={s:i for i,s in enumerate(st)}
    e0=M[ix[0],ix[0]].real; e1=M[ix[1],ix[1]].real-e0
    h={r:M[ix[1<<r],ix[1]] for r in range(1,L) if (1<<r) in ix}
    other=max(abs(h[r]) for r in h if r not in (1,L-1))
    addj(J,k,dict(s=-e0/L,u=-e1,t=-h[1],f=-M[ix[1],ix[0]]))
    return other
def run(L,J,P4rule):
    for k in (2,3):
        P,S=schurP(L,J,k); st=[int(x) for x in P]; o=fit(L,st,S[k],J,k)
    P,S,st2,K=levels(L,J,4); o4=fit(L,st2,K[2],J,4)
    P,S,st2,K=levels(L,J,6)
    K4=K[2]; ix2={s:i for i,s in enumerate(st2)}
    keep=np.array([i for i,s in enumerate(st2) if P4rule(gaps(s,L))]); rest=np.setdiff1d(np.arange(len(st2)),keep)
    oo=np.concatenate([keep,rest])
    w=np.linalg.eigvalsh(K4[np.ix_(rest,rest)]); 
    print('  K3|P2 max %.1e  K4|P4 max %.1e  K4|rest min eig %.4f  longer-range K4 hop %.1e'%(abs(K[1]).max(),abs(K4[np.ix_(keep,keep)]).max(),w.min(),o4))
    M=series_schur([K[j][np.ix_(oo,oo)] for j in (2,3,4)],np.arange(len(keep)))
    st4=[st2[i] for i in keep]
    o5=fit(L,st4,M[1],J,5)
    # recompute with order-5 counterterm
    P,S,st2,K=levels(L,J,6)
    M=series_schur([K[j][np.ix_(oo,oo)] for j in (2,3,4)],np.arange(len(keep)))
    K5,K6=M[1],M[2]; ix={s:i for i,s in enumerate(st4)}
    print('  K5|P4 after ct max %.1e'%abs(K5).max())
    print('  K6 N=1 hops:',{r:np.round(K6[ix[1<<r],ix[1]],5) for r in range(1,L//2+1) if (1<<r) in ix})
    # two-body: N=2 single-particle moves vs N=1 hop, correlated moves, N-changing
    e0=K6[ix[0],ix[0]]; cre={y:K6[ix[1<<y],ix[0]] for y in range(L) if (1<<y) in ix}
    dev=0;corr=0;nchg=0;where=None
    for a in st4:
        for b in st4:
            if a==b: continue
            v=K6[ix[a],ix[b]]
            if abs(v)<1e-11: continue
            if popc(a)==popc(b):
                d=a^b
                if popc(d)==2:
                    x=(b&d).bit_length()-1; y=(a&d).bit_length()-1
                    r=(y-x)%len(bin(0))  # placeholder
                    r=(y-x)%L; ref=K6[ix[1<<r],ix[1]] if (1<<r) in ix else 0
                    if abs(v-ref)>dev: dev=abs(v-ref); where=(bin(b),bin(a))
                else: corr=max(corr,abs(v))
            else:
                if abs(popc(a)-popc(b))==1 and ((a&b) in (a,b)):
                    y=(a^b).bit_length()-1; ref=cre[y] if popc(a)>popc(b) else np.conj(cre[y]); nchg=max(nchg,abs(v-ref))
                else: nchg=max(nchg,abs(v))
    print('  K6 two-body hop deviation %.2e at %s ; correlated %.1e ; N-changing (beyond 1-body) %.1e'%(dev,where,corr,nchg))
if __name__=='__main__':
    L=int(sys.argv[1]); mode=sys.argv[2]
    al=1.3+0.2j; be=-0.8+0.1j
    if mode=='X3': p=al*al-al*be+be*be; rule=lambda g: all(x!=4 for x in g)
    elif mode=='X4': p=(al*al+be*be)/2; rule=lambda g: all(x!=3 for x in g)
    elif mode=='gen': p=(al*al+be*be)/2+0.7+0.4j; rule=lambda g: all(x>=5 for x in g)
    elif mode=='q3': al,be,p=1,-1,3; rule=lambda g: all(x!=4 for x in g)
    elif mode=='q1': al,be,p=1,-1,1; rule=lambda g: all(x!=3 for x in g)
    J={0:dict(v=1.),1:dict(a=al,b=be),2:dict(p=p)}
    if len(sys.argv)>3: J[2].update(v=0.3,a=0.2j,b=-0.1); J[3]=dict(v=.1,u=.2,t=.1j,p=.2,f=.1,a=.15,b=-.1j)
    print(mode,'L',L,'alpha',al,'beta',be,'p',np.round(p,4)); run(L,J,rule)
