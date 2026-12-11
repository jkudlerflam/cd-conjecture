import numpy as np, itertools
rng = np.random.default_rng(11)
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);I=np.eye(2)
def kron(*a):
    o=np.eye(1)
    for x in a:o=np.kron(o,x)
    return o
def majo(nq):
    g=[]
    for i in range(nq):
        g.append(kron(*([Z]*i+[X]+[I]*(nq-i-1)))); g.append(kron(*([Z]*i+[Y]+[I]*(nq-i-1))))
    return g
# (1) locality: open chain of L=3 sites (6 qubits), global JW vs sum of local 2-site bonds embedded
def Hglob(A,B,L):
    g=majo(2*L); H=0
    for j in range(L):
        for a in range(4):
            for b in range(4):
                H=H+(1j/4)*A[a,b]*g[4*j+a]@g[4*j+b]
                if j<L-1: H=H+(1j/4)*2*B[a,b]*g[4*j+a]@g[4*(j+1)+b]
    return H
def bond(A,B):
    g=majo(4); h=0
    for a in range(4):
        for b in range(4):
            h=h+0.5*(1j/4)*A[a,b]*(g[a]@g[b]+g[4+a]@g[4+b])+(1j/4)*2*B[a,b]*g[a]@g[4+b]
    return h
A=rng.normal(size=(4,4));A=A-A.T;B=rng.normal(size=(4,4))
L=3;Hg=Hglob(A,B,L);hb=bond(A,B)
Hl=np.kron(hb,np.eye(4))+np.kron(np.eye(4),hb)
# on-site half-weights at ends: add missing halves
g=majo(2);onsite=sum((1j/4)*A[a,b]*g[a]@g[b] for a in range(4) for b in range(4))*0.5
Hl=Hl+np.kron(onsite,np.eye(16))+np.kron(np.eye(16),onsite)
print('(1) locality: |H_global - sum bonds| =',np.abs(Hg-Hl).max(),' hermitian:',np.abs(Hl-Hl.conj().T).max())
# (2) Casimir with N0=8 and unequal velocities: c_fit vs N0/4
def hk(A,B,k): return 1j*(A+B*np.exp(1j*k)-B.T*np.exp(-1j*k))
def E0(A,B,L,anti):
    ks=2*np.pi*(np.arange(L)+(0.5 if anti else 0))/L
    return -0.25*sum(np.abs(np.linalg.eigvalsh(hk(A,B,k))).sum() for k in ks)
# check normalization vs ED at L=2 sites periodic fermions? use open? skip: fix via Casimir of known 4-strand (c=2)
def zeros_info(A,B,nk=200001):
    ks=np.linspace(-np.pi,np.pi,nk,endpoint=False)
    ev=np.array([np.linalg.eigvalsh(hk(A,B,k)) for k in ks[::50]])
    return ev
def count0(A,B):
    zs=np.exp(2j*np.pi*np.arange(9)/9)
    vals=[np.linalg.det(1j*(A*z+B*z*z-B.T))for z in zs]
    coef=np.linalg.solve(np.vander(zs,9,increasing=True),vals)
    r=np.roots(coef[::-1]); on=r[np.abs(np.abs(r)-1)<1e-6]
    return on
found=0
for t in range(20000):
    A=rng.normal(size=(4,4));A=A-A.T;B=rng.normal(size=(4,4))
    on=count0(A,B)
    if len(on)==8 and np.min(np.abs(np.subtract.outer(on,on))+np.eye(8)*9)>0.05: found+=1; break
print('(2) found generic N0=8 sample after',t,'tries; zeros k=',np.round(np.sort(np.angle(on)),3))
# velocities: slope of |eigenvalue| at each zero
vs=[]
for z in on:
    k=np.angle(z); dk=1e-6
    e1=np.linalg.eigvalsh(hk(A,B,k+dk)); e0=np.linalg.eigvalsh(hk(A,B,k-dk))
    i=np.argmin(np.abs(np.linalg.eigvalsh(hk(A,B,k))))
    vs.append(abs(e1[i]-e0[i])/(2*dk))
vs=np.array(vs); print('   velocities',np.round(vs,3))
# Casimir with Hamiltonian H=(i/4)sum g h g : single-Majorana-mode energy eps; E0 = -(1/4)sum|eps| over k in BZ (all bands)
for anti in (True,False):
    Ls=np.array([400,800,1600]); E=np.array([E0(A,B,int(l),anti) for l in Ls])
    # fit E = e L + b + a/L  (a = -pi c_eff v/6 with sum c_i v_i)
    M=np.vstack([Ls,np.ones(3),1/Ls]).T; e,b,a=np.linalg.solve(M,E)
    print('   anti' if anti else '   per ', 'a=',a,' -6a/pi=',-6*a/np.pi,' predicted sum(v_i)/4 *(1 or -2 for R) =',vs.sum()/4)
