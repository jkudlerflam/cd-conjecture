# Independent check of Theorem R (fermionic_ring) -- does NOT import fring.py.
import numpy as np, itertools
from scipy.linalg import expm
rng=np.random.default_rng(7)
a=np.array([[0,1],[0,0]],complex); ad=a.T.copy(); n1=np.diag([0,1.]).astype(complex); Z=np.diag([1,-1.]).astype(complex); I2=np.eye(2)
class Ring:
    def __init__s(self): pass
    def __init__(self,L,t=1.,V=0.,mu=.3,t2=0.):
        self.L=L; D=2**L; self.D=D
        def op(o,i):
            out=np.eye(1)
            for j in range(L): out=np.kron(out,o if j==i else I2)
            return out
        self.op=op
        self.Zs=[op(Z,i) for i in range(L)]
        self.P=np.eye(D)
        for z in self.Zs: self.P=self.P@z
        def strl(x):
            s=np.eye(D)
            for j in range(x): s=s@self.Zs[j]
            return s
        self.strl=strl
        self.c=[strl(j)@op(a,j) for j in range(L)]
        terms=[]
        for i in range(L):
            j=(i+1)%L
            terms.append(({i,j}, -t*(op(ad,i)@op(a,j)+op(ad,j)@op(a,i))))
            if V: terms.append(({i,j}, V*op(n1,i)@op(n1,j)))
            terms.append(({i}, mu*op(n1,i)))
            if t2:
                k=(i+2)%L
                terms.append(({i,j,k}, -t2*(op(ad,i)@op(a,k)+op(ad,k)@op(a,i))))
        self.terms=terms
        self.Pi={q:(np.eye(D)+q*self.P)/2 for q in (1,-1)}
    def mono_basis(self,X):
        X=sorted(X); B=[]
        for choice in itertools.product(range(4),repeat=len(X)):
            M=np.eye(self.D,dtype=complex)
            for x,ch in zip(X,choice):
                cx=self.c[x]
                M=M@[np.eye(self.D),cx,cx.conj().T,cx.conj().T@cx][ch]
            B.append(M)
        return B
    def fit(self,X,target,qo,qi):
        B=self.mono_basis(X)
        A=np.array([(self.Pi[qo]@b@self.Pi[qi]).ravel() for b in B]).T
        coef,*_=np.linalg.lstsq(A,(self.Pi[qo]@target@self.Pi[qi]).ravel(),rcond=None)
        f=sum(cf*b for cf,b in zip(coef,B))
        res=np.linalg.norm(self.Pi[qo]@f@self.Pi[qi]-self.Pi[qo]@target@self.Pi[qi])/max(1e-300,np.linalg.norm(self.Pi[qo]@target@self.Pi[qi]))
        return f,res
    def Hspin(self,S):
        return sum(k for X,k in self.terms if not (X&S))
    def Hferm(self,S,s):
        H=np.zeros((self.D,self.D),complex); res=0
        for X,k in self.terms:
            if X&S: continue
            if 0 in X and self.L-1 in X:  # crosses cut: F_s by definition (agree on output parity sector s... see R0b)
                f,r=self.fit(X,k,s,s); res=max(res,r); H+=f
            else: H+=k
        return H,res

def run(R,comps,beta=3.0,check_sector=True,drop_koszul=False):
    """comps: list of dict(events=[(tau,X,opmatrix_full,parity,strands_before,strands_after)],
       defects=[(site,t_start,t_end)] (t_end<t_start => wraps through 0), strands0 = strands at 0+)"""
    L=R.L
    def S_at(tau):
        S=set()
        for c in comps:
            for (x,ta,tb) in c['defects']:
                if (ta<tb and ta<tau<tb) or (ta>tb and (tau>ta or tau<tb)): S.add(x)
        return S
    evs=sorted([(e[0],ci,e) for ci,c in enumerate(comps) for e in c['events']],key=lambda z:z[0])
    times=[0]+[z[0] for z in evs]+[beta]
    # spin side: T-ordered, later times to the left
    M=np.eye(R.D,dtype=complex)
    for k in range(len(times)-1):
        u=times[k+1]-times[k]; mid=(times[k]+times[k+1])/2
        M=expm(-u*R.Hspin(S_at(mid)))@M
        if k<len(evs): M=evs[k][2][2]@M
    spin=np.trace(M); spin_sec={q:np.trace(R.Pi[q]@M) for q in (1,-1)}
    n0=sum(len(c['strands0']) for c in comps)%2
    # Koszul sign: odd events, pairs in different comps with tau_e>tau_e' and c(e)<c(e')
    odd=[(z[0],z[1]) for z in evs if z[2][3]==1]
    ks=1
    for (t1,c1),(t2,c2) in itertools.product(odd,odd):
        if c1<c2 and t1>t2: ks=-ks
    if drop_koszul: ks=1
    out={}; maxres=0
    for s in (1,-1):
        fs=[]
        for (tau,ci,e) in evs:
            _,X,A,pi,sb,sa=e
            Gb=np.eye(R.D); Ga=np.eye(R.D)
            for x in sb: Gb=Gb@R.strl(x)
            for x in sa: Ga=Ga@R.strl(x)
            qi=s*(-1)**(len(sb)%2); qo=s*(-1)**(len(sa)%2)
            f,r=R.fit(set(X),Ga@A@Gb,qo,qi); maxres=max(maxres,r); fs.append(f)
        Mf=np.eye(R.D,dtype=complex)
        for k in range(len(times)-1):
            u=times[k+1]-times[k]; mid=(times[k]+times[k+1])/2
            H,r=R.Hferm(S_at(mid),s); maxres=max(maxres,r)
            Mf=expm(-u*H)@Mf
            if k<len(evs): Mf=fs[k]@Mf
        TA=ks*np.trace(Mf); TP=ks*np.trace(R.P@Mf)
        out[s]=0.5*(TA+s*(-1)**n0*TP)
    ferm=out[1]+out[-1]
    rel=abs(ferm-spin)/abs(spin)
    sec={s:abs(out[s]-spin_sec[s*(-1)**n0])/abs(spin) for s in (1,-1)}
    return dict(spin=spin,ferm=ferm,rel=rel,sec_err=sec,maxfitres=maxres,sec_vals={s:(spin_sec[s*(-1)**n0],out[s]) for s in (1,-1)})

def rop(R,X,par):
    X=sorted(X); d=2**len(X)
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    pz=np.diag([(-1)**bin(i).count('1') for i in range(d)])
    A=(A+(-1)**par*pz@A@pz)/2
    # embed on sites X of ring (adjacent-in-list ordering by kron with permutation)
    L=R.L; full=np.zeros((R.D,R.D),complex)
    for i in range(R.D):
        bi=[(i>>(L-1-j))&1 for j in range(L)]
        for j in range(R.D):
            bj=[(j>>(L-1-k))&1 for k in range(L)]
            if any(bi[k]!=bj[k] for k in range(L) if k not in X): continue
            ii=int(''.join(str(bi[k]) for k in X),2); jj=int(''.join(str(bj[k]) for k in X),2)
            full[i,j]=A[ii,jj]
    return full

def E(t,X,A,pi,sb,sa): return (t,X,A,pi,sb,sa)
res={}
# 1 auditor configuration
R=Ring(5,mu=.3)
c1=dict(defects=[(2,.7,2.2)],strands0=[],events=[E(.7,[2],R.op(ad.T.T@np.eye(2) if False else np.array([[0,0],[1,0]],complex),2),1,[],[2]),E(2.2,[2],R.op(np.array([[0,1],[0,0]],complex),2),1,[2],[])])
res['1 auditor XX L5']=run(R,[c1])
# 2 across tau=0
c2=dict(defects=[(2,2.2,.7)],strands0=[2],events=[E(.7,[2],R.op(a,2),1,[2],[]),E(2.2,[2],R.op(ad,2),1,[],[2])])
res['2 XX L5 across tau0']=run(R,[c2])
for L in (5,6):
    R=Ring(L,V=.7,mu=.3,t2=.4)
    # 3 defect at cut-adjacent cells 0 and L-1, random ops
    cA=dict(defects=[(0,.4,1.9)],strands0=[],events=[E(.4,[0],rop(R,[0],1),1,[],[0]),E(1.9,[0],rop(R,[0],1),1,[0],[])])
    cB=dict(defects=[(L-1,1.1,2.6)],strands0=[],events=[E(1.1,[L-1],rop(R,[L-1],1),1,[],[L-1]),E(2.6,[L-1],rop(R,[L-1],1),1,[L-1],[])])
    res[f'3 XXZ+NNN L{L} cut-adjacent two polymers']=run(R,[cA,cB])
    # 4 NEW: cut-crossing odd event (chi=1) while another polymer holds a strand (nu=1), across tau=0 too
    cC=dict(defects=[(L-1,1.0,2.0)],strands0=[],events=[E(1.0,[0,L-1],rop(R,[0,L-1],1),1,[],[L-1]),E(2.0,[L-1],rop(R,[L-1],1),1,[L-1],[])])
    cD=dict(defects=[(2,2.5,1.5)],strands0=[2],events=[E(1.5,[2],rop(R,[2],1),1,[2],[]),E(2.5,[2,3],rop(R,[2,3],1),1,[],[2])])
    res[f'4 XXZ+NNN L{L} chi=1 event with other strand alive, wrap']=run(R,[cC,cD])
    res[f'4neg same w/o Koszul']=run(R,[cC,cD],drop_koszul=True)
    # 5 NEW: string crossing cut inside an EVEN event (hop of defect across the cut) 
    cE=dict(defects=[(1,.3,1.2),(L-1,1.2,2.4)],strands0=[],events=[E(.3,[1],rop(R,[1],1),1,[],[1]),E(1.2,[0,1,L-1],rop(R,[0,1,L-1],0),0,[1],[L-1]),E(2.4,[L-1],rop(R,[L-1],1),1,[L-1],[])])
    cF=dict(defects=[(3,.8,2.0)],strands0=[],events=[E(.8,[3],rop(R,[3],1),1,[],[3]),E(2.0,[3],rop(R,[3],1),1,[3],[])])
    res[f'5 XXZ+NNN L{L} defect hops across cut, other polymer']=run(R,[cE,cF])
for k,v in res.items():
    print(f"{k:55s} spin={v['spin'].real: .10g}{v['spin'].imag:+.2g}j rel={v['rel']:.2e} sec_err={ {s:f'{e:.1e}' for s,e in v['sec_err'].items()} } fitres={v['maxfitres']:.1e}")
