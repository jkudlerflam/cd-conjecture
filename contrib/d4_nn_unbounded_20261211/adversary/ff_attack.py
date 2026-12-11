"""Attack on nogo/ff4.py (c <= 2 for quadratic NN chains in 4 site-local Majoranas).
Independent method: eigenvalue branches of h(k)=i(A+B e^{ik}-B^T e^{-ik}) on a fine grid, count zero crossings of
eigenvalue branches (sign changes of sorted eigenvalues relative to 0), and hill-climb to MAXIMISE the count.
Also free-fermion entanglement of a long infinite chain for the best bond (c from S(l) vs log l)."""
import numpy as np
rng=np.random.default_rng(11)
m2=4
ks=np.linspace(-np.pi,np.pi,1201,endpoint=False)
def N_cross(A,B):
    ev=np.array([np.linalg.eigvalsh(1j*(A+B*np.exp(1j*k)-B.T*np.exp(-1j*k))) for k in ks])
    npos=(ev>0).sum(1)
    return int(np.abs(np.diff(np.r_[npos,npos[0]])).sum())
def rnd():
    A=rng.normal(size=(m2,m2));A=A-A.T;B=rng.normal(size=(m2,m2));return A,B
best=0;bestAB=None
for trial in range(40):
    A,B=rnd();A*=rng.uniform(0,2);n=N_cross(A,B)
    for it in range(150):
        A2=A+0.2*rng.normal(size=A.shape);A2=(A2-A2.T)/2+ (A-A.T)/2*0; A2=A2-A2.T; A2/=2
        B2=B+0.2*rng.normal(size=B.shape)
        n2=N_cross(A2,B2)
        if n2>=n: A,B,n=A2,B2,n2
    if n>best: best,bestAB=n,(A,B)
print("max crossings found",best,"-> c =",best/4)
# entanglement check of best bond: Majorana correlation Gamma = sign(h) in real space
A,B=bestAB; Lr=400
H=np.zeros((m2*Lr,m2*Lr))
for j in range(Lr):
    H[m2*j:m2*j+m2,m2*j:m2*j+m2]+=A
    jj=(j+1)%Lr
    H[m2*j:m2*j+m2,m2*jj:m2*jj+m2]+=B; H[m2*jj:m2*jj+m2,m2*j:m2*j+m2]-=B.T
w,U=np.linalg.eigh(1j*H)
G=(U*np.sign(w))@U.conj().T   # <i gamma gamma> structure
def S(l):
    g=G[:m2*l,:m2*l]; nu=np.clip(np.abs(np.linalg.eigvalsh(g)),0,1-1e-15)
    nu=nu[::2] if False else nu
    p=(1+nu)/2; q=1-p
    return -0.5*np.sum(p*np.log(p+1e-300)+q*np.log(q+1e-300))
ls=np.array([10,20,40,80,160]); Ss=np.array([S(l) for l in ls])
# periodic ring of Lr: S = c/3 log(Lr/pi sin(pi l/Lr))
x=np.log(Lr/np.pi*np.sin(np.pi*ls/Lr))
print("c_ent (ring chord fit)",3*np.polyfit(x,Ss,1)[0])
