"""Auditor's independent check of K4|P2 = c3 D3 + c4 D4 with general jets and one-body counterterms fitted on N<=1."""
import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep4/b')
from eff4 import mybond, embed, series_schur
from scipy import sparse
KEYS=['v','u','t','p','f','a','b']
CPLX={'t','p','f','a','b'}
def Hs(L,J,order=4):
    out=[]
    for k in range(order+1):
        d=dict(J.get(k,{})); s=d.pop('s',0)
        M=embed(L,mybond(**d)) if d else sparse.csr_matrix((1<<L,1<<L),dtype=complex)
        out.append((M+s*L*sparse.identity(1<<L,format='csr')).tocsr())
    return out
def schurP(L,J,order=4):
    H=Hs(L,J,order); d0=np.asarray(H[0].diagonal()).real
    P=np.flatnonzero(abs(d0)<1e-9); rem=np.setdiff1d(np.arange(1<<L),P); Di=sparse.diags(1/d0[rem])
    A=[h[P][:,P].toarray() for h in H]; B=[h[P][:,rem].tocsr() for h in H]; C=[h[rem][:,rem].tocsr() for h in H]
    G=[Di]
    for m in range(1,order+1):
        acc=sum((C[k]@G[m-k] for k in range(1,m+1)),sparse.csr_matrix(G[0].shape,dtype=complex)); G.append((-Di@acc).tocsr())
    S=[]
    for m in range(order+1):
        s=A[m].astype(complex).copy()
        for i in range(order+1):
            for g in range(order+1):
                j=m-i-g
                if 0<=j<=order: s-=(B[i]@G[g]@B[j].conj().T).toarray()
        S.append(s)
    return P,S
def onebody(L,P,S):
    ix={s:i for i,s in enumerate(P)}
    e0=S[ix[0],ix[0]]
    u=S[ix[1],ix[1]]-e0
    t=S[ix[2],ix[1]]   # particle 0 -> 1
    f=S[ix[1],ix[0]]
    return dict(s=-e0/L,u=-u.real,t=-t,f=-f), dict(e0=e0,u=u,t=t,f=f)
def addj(J,k,d):
    J.setdefault(k,{})
    for kk,v in d.items(): J[k][kk]=J[k].get(kk,0)+v
def popc(x): return bin(x).count('1')
def gaps(x,L):
    o=[j for j in range(L) if x>>j&1]
    if len(o)<2: return [L] if o else []
    return [(o[(i+1)%len(o)]-o[i])%L for i in range(len(o))]
def run(L,J,verbose=True):
    # fit order 2 then 3 counterterms
    for k in (2,3):
        P,S=schurP(L,J,k)
        ct,raw=onebody(L,P,S[k]); addj(J,k,{kk:(v.real if kk in ('s','u') else v) for kk,v in ct.items()})
    P,S=schurP(L,J,4)
    gs=[gaps(x,L) for x in P]
    P2=np.array([i for i,g in enumerate(gs) if all(gg>=3 for gg in g)]); R=np.setdiff1d(np.arange(len(P)),P2)
    out={}
    out['S1max']=abs(S[1]).max()
    out['S2_P2rows']=abs(S[2][P2]).max()
    w=np.linalg.eigvalsh(S[2][np.ix_(R,R)]); out['S2R_min']=w.min()
    out['S3_P2']=abs(S[3][np.ix_(P2,P2)]).max()
    order=np.concatenate([P2,R])
    T=[S[k][np.ix_(order,order)] for k in (2,3,4)]
    K=series_schur(T,np.arange(len(P2)))
    K4=K[2]; out['K4herm']=abs(K4-K4.conj().T).max()
    st=[int(x) for x in P[P2]]; ix={s:i for i,s in enumerate(st)}
    e0=K4[ix[0],ix[0]].real; e1=K4[ix[1],ix[1]].real-e0
    V={}
    for g in range(3,L//2+1): V[g]=K4[ix[1|(1<<g)],ix[1|(1<<g)]].real-e0-2*e1
    out['V']=V
    # off-diagonal two-body: compare N=2 single-particle moves and creations with N=1/N=0 amplitudes
    hop1={}; 
    for y in range(L):
        if (1<<y) in ix: hop1[y]=K4[ix[1<<y],ix[1]]
    cre={y:K4[ix[1<<y],ix[0]] for y in range(L)}
    dev=0; devc=0; devN=0
    for a in st:
        for b in st:
            if a==b: continue
            v=K4[ix[a],ix[b]]
            na,nb=popc(a),popc(b)
            if na==nb:
                d=a^b
                if popc(d)==2:
                    x=(b&d).bit_length()-1; y=(a&d).bit_length()-1
                    ref=hop1[(y-x)%L]
                    dev=max(dev,abs(v-ref))
                else: devc=max(devc,abs(v))
            elif na==nb+1 and (a&b)==b:
                y=(a^b).bit_length()-1; devN=max(devN,abs(v-cre[y]))
            elif nb==na+1 and (a&b)==a:
                y=(a^b).bit_length()-1; devN=max(devN,abs(v-np.conj(cre[y])))
            else: devc=max(devc,abs(v))
    out['dev_hop_2body']=dev; out['corr_or_other']=devc; out['dev_create']=devN
    # three-body additivity
    td=0
    for s in st:
        if popc(s)==3:
            g=gaps(s,L); pred=e0+3*e1+sum(V.get(min(gg,L-gg) if False else gg,0) if gg<=L//2 else 0 for gg in g)
            td=max(td,abs(K4[ix[s],ix[s]].real-pred))
    out['threebody_dev']=td
    return out
def rnd(rng,amp,keys=KEYS):
    return {k:(amp*(rng.normal()+1j*rng.normal()) if k in CPLX else amp*rng.normal()) for k in keys}
if __name__=='__main__':
    L=int(sys.argv[1]); nt=int(sys.argv[2]); seed=int(sys.argv[3]) if len(sys.argv)>3 else 0
    rng=np.random.default_rng(seed)
    for tr in range(nt):
        al=1+0.5*(rng.normal()+1j*rng.normal()); be=-1+0.5*(rng.normal()+1j*rng.normal()); p=rng.normal()*2+1j*rng.normal()
        if tr==0: al,be,p=1,-1,1
        if tr==1: al,be,p=1,-1,3
        J={0:dict(v=1.),1:dict(a=al,b=be,v=0.3*rng.normal()),2:dict(p=p,v=0.3*rng.normal(),a=0.3*(rng.normal()+1j*rng.normal()),b=0.3*(rng.normal()+1j*rng.normal())),3:rnd(rng,0.3)}
        if tr<2: J={0:dict(v=1.),1:dict(a=al,b=be),2:dict(p=p)}
        o=run(L,J)
        c3=2/3*abs(p-(al*al-al*be+be*be))**2; c4=abs(p-(al*al+be*be)/2)**2
        print(f"trial {tr}: alpha={al:.3f} beta={be:.3f} p={p:.3f}")
        print("  checks S1 %.1e S2(P2 rows) %.1e S2|R min %.3f S3|P2 %.1e K4herm %.1e"%(o['S1max'],o['S2_P2rows'],o['S2R_min'],o['S3_P2'],o['K4herm']))
        print("  V:",{g:round(v,10) for g,v in o['V'].items()}, " formula c3=%.10f c4=%.10f  gap2pen=%.6f"%(c3,c4,abs(al-be)**2/2))
        print("  dev hop2body %.1e corr %.1e create %.1e 3body %.1e"%(o['dev_hop_2body'],o['corr_or_other'],o['dev_create'],o['threebody_dev']),flush=True)
