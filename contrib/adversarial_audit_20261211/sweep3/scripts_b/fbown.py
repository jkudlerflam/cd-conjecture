import numpy as np, itertools, json, sys
import scipy.sparse as sp
p=json.load(open('/home/user/cd-conjecture/contrib/d4_multicritical_20261211/constructions_species/search_s1.json'))['results'][0]['p']
def mybond(p):
    h=np.zeros((16,16)); I=lambda a,b:4*a+b
    t={}
    for x,(a,b),mir in zip(p[:6],[(1,0),(2,0),(3,0),(2,1),(3,1),(3,2)],[(1,0),(1,1),(1,2),(2,1),(2,2),(3,2)]):
        t[(a,b)]=x; t[mir]=x
    for (a,b),x in t.items():
        h[I(a-1,b+1),I(a,b)]-=x; h[I(a,b),I(a-1,b+1)]-=x
    for (a,b),x in {(2,0):p[14],(2,1):p[15],(3,0):p[15]}.items():
        h[I(a-2,b+2),I(a,b)]-=x; h[I(a,b),I(a-2,b+2)]-=x
    U=[0,0,p[6],p[7]]
    V=np.zeros((4,4))
    for x,(a,b) in zip(p[8:14],[(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]): V[a,b]=V[b,a]=x
    for a in range(4):
        for b in range(4): h[I(a,b),I(a,b)]+=0.5*(U[a]+U[b])+V[a,b]
    return h
def bands(h,L,n):
    def comps(L,n):
        if L==0:
            if n==0: yield ()
            return
        for q in range(min(3,n)+1):
            for r in comps(L-1,n-q): yield (q,)+r
    S=list(comps(L,n)); idx={s:i for i,s in enumerate(S)}
    nz=[(a,b,h[a,b]) for a in range(16) for b in range(16) if abs(h[a,b])>1e-14]
    R=[];C=[];D=[]
    for i,s in enumerate(S):
        for j in range(L):
            j2=(j+1)%L; b=4*s[j]+s[j2]
            for a,bb,v in nz:
                if bb!=b: continue
                t=list(s);t[j]=a//4;t[j2]=a%4
                R.append(idx[tuple(t)]);C.append(i);D.append(v)
    H=sp.csr_matrix((D,(R,C)),shape=(len(S),)*2)
    # orbits
    seen=set();reps=[]
    for s in S:
        if s in seen: continue
        orb=[s[j:]+s[:j] for j in range(L)]
        seen.update(orb);reps.append(orb)
    E=[]
    for K in range(L):
        cols=[]
        for orb in reps:
            v=np.zeros(len(S),complex)
            for j,o in enumerate(orb): v[idx[o]]+=np.exp(-2j*np.pi*K*j/L)
            nv=np.linalg.norm(v)
            if nv>1e-9: cols.append(v/nv)
        B=np.array(cols).T
        HK=B.conj().T@(H@B)
        E.append(np.linalg.eigvalsh(HK)[0])
    return np.array(E)
h=mybond(p)
L=int(sys.argv[1]); NM=int(sys.argv[2])
E={n:bands(h,L,n) for n in range(1,NM+1)}
for n in E:
    K=int(np.argmin(E[n]))
    # continuum
    C=np.inf
    for m in range(1,n//2+1):
        for k in range(L):
            C=min(C,E[m][k]+E[n-m][(K-k)%L])
    print(L,n,'K',K,'e_n',round(E[n][K]/n,5),'gap',round(C-E[n][K],4) if n>1 else '-',flush=True)
print('E1(k)',np.round(E[1],4))
