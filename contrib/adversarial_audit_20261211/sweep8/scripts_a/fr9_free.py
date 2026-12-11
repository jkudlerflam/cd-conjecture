import numpy as np, itertools
# free-fermion ring, twist s: hop across cut multiplied by -s (s=-1 periodic). levels -2cos k - mu
def levels(J,s,mu):
    th = 0.0 if s==-1 else 0.5
    k = 2*np.pi*(np.arange(J)+th)/J
    return -2*np.cos(k)-mu
mu=0.3; kF=np.arccos(-mu/2); vF=2*np.sin(kF)
print("kF/pi",kF/np.pi,"vF",vF)
# (1) Dirichlet: J*min|eps|, soft count with delta=half level spacing at kF = pi vF/J
rows=[]
for J in range(20,3001):
    for s in (-1,1):
        e=levels(J,s,mu); d=np.pi*vF/J
        m=int(np.sum(np.abs(e)<d)); rows.append((J,s,J*np.min(np.abs(e)),m))
r=np.array(rows)
print("min J*min|eps| over J<=3000:",r[:,2].min(),"at J",int(r[r[:,2].argmin(),0]))
print("max soft count m with delta=pi vF/J:",int(r[:,3].max()),"; distribution",np.bincount(r[:,3].astype(int)))
# (2) hard P covariance bound sup_tau ||g|| <= 1/(1-exp(-beta delta)) and its J growth at fixed beta
for beta in (2.0,20.0):
    out=[]
    for J in (50,200,800,3200):
        e=levels(J,-1,mu); d=np.pi*vF/J; H=e[np.abs(e)>=d]
        taus=np.linspace(1e-6,beta-1e-6,400)
        g=max(np.max(np.where(H>0,np.exp(-t*H)/(1-np.exp(-beta*H)),np.exp(-(beta-t)*np.abs(H))/(1-np.exp(-beta*np.abs(H))))) for t in taus)
        out.append((J,round(g,3),round(1/(1-np.exp(-beta*d)),3)))
    print("beta",beta,"(J, sup||g1P||, bound):",out)
# (3) free Z_P/Z_A vs -J pi/(4 beta v) per Fermi point (2 Fermi points)
for beta in (2.0,5.0,20.0):
    for J in (101,401,1601):
        e=levels(J,-1,mu)
        lr=np.sum(np.log(np.abs(np.tanh(beta*e/2))))
        print(f"beta={beta} J={J} log|ZP/ZA|={lr:.3f} pred(2 FP)={-2*J*np.pi/(4*beta*vF):.3f}")
