import sys, numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
L=int(sys.argv[1]); comp=tuple(int(c) for c in sys.argv[2]); J=float(sys.argv[3]); PHI=float(sys.argv[4]) if len(sys.argv)>4 else 0.2
N=sum(comp); V={3:-2.0,5:-2.0,7:-2.0}
def ok(xs):
    xs=sorted(xs)
    if len(set(xs))<len(xs): return None
    for i in range(len(xs)):
        g=(xs[(i+1)%len(xs)]-xs[i])%L or L
        if g<3 or g==4: return None
    return tuple(xs)
states=[]
def rec(xs):
    if len(xs)==N:
        c=[0,0,0]
        for x in xs: c[x%3]+=1
        if ok(xs) and tuple(c)==comp: states.append(tuple(xs))
        return
    for j in range((xs[-1]+3) if xs else 0,L):
        if xs and j-xs[-1]==4: continue
        rec(xs+[j])
rec([]); idx={s:i for i,s in enumerate(states)}; n=len(states)
def wrap(d): d%=L; return d-L if d>L//2 else d
diag=[];R=[];C=[];A=[];Dv=[]  # Dv: displacement vector per residue
for a,s in enumerate(states):
    e=2*N+sum(V.get((s[(i+1)%N]-s[i])%L or L,0.0) for i in range(N)); diag.append(e)
    S=set(s)
    for x in s:
        for d in (3,-3):
            ns=ok([z for z in s if z!=x]+[(x+d)%L])
            if ns:
                dv=[0,0,0]; dv[x%3]=d; R.append(idx[ns]);C.append(a);A.append(-1.0);Dv.append(dv)
        y=(x+5)%L
        if y in S:
            for (d1,d2,amp) in ((2,4,J),(-4,-2,J),(-1,1,J)):
                x2=(x+d1)%L;y2=(y+d2)%L
                ns=ok([z for z in s if z not in (x,y)]+[x2,y2])
                if not ns: continue
                b=idx[ns]
                # match by residue: residue of x goes to whichever new site has same residue
                dv=[0,0,0]
                for old in (x,y):
                    new=x2 if x2%3==old%3 else y2
                    dv[old%3]=wrap(new-old)
                R+=[b,a];C+=[a,b];A+=[-amp,-amp];Dv+=[dv,[-v for v in dv]]
R=np.array(R);C=np.array(C);A=np.array(A);Dv=np.array(Dv,float)
Dg=sparse.diags(diag)
def E(phi):
    ph=np.exp(1j*(Dv@np.asarray(phi))/L)
    H=Dg+sparse.coo_matrix((A*ph,(R,C)),shape=(n,n)).tocsr()
    return eigsh(H,k=1,which='SA',tol=1e-13)[0][0]
e0=E([0,0,0]); ea=[E(PHI*np.eye(3)[a]) for a in range(3)]
Cm=np.zeros((3,3))
for a in range(3):
    Cm[a,a]=2*(ea[a]-e0)/PHI**2
    for b in range(a+1,3):
        Cm[a,b]=Cm[b,a]=(E(PHI*(np.eye(3)[a]+np.eye(3)[b]))-ea[a]-ea[b]+e0)/PHI**2
u=np.ones(3)/np.sqrt(3)
P=np.eye(3)-np.outer(u,u); lab=np.linalg.eigvalsh(P@Cm@P)
print('E0',e0,'L*Ceigs',np.round(L*np.linalg.eigvalsh(Cm),4),'L*charge',round(L*u@Cm@u,4),'L*label',np.round(L*np.sort(lab)[1:],4))
