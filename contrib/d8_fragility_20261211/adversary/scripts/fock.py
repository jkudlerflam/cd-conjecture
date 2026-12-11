import json,sys,numpy as np
V='/home/user/wt/adversary2/contrib/d8_fragility_20261211/vertices/'
d=json.load(open(V+sys.argv[1])); n=int(d['n'])
T=np.array([[float(x) for x in r] for r in d['T_over_absT00_str']]); u=d['u_over_absT00']; chi=d['chi_over_absT00']
M=np.eye(n)*u+0j
for i in range(n-1): M[i,i+1]=1j*chi; M[i+1,i]=-1j*chi
N=400000; ks=2*np.pi*(np.arange(N)+0.5)/N-np.pi
H=np.exp(1j*ks)[:,None,None]*T+np.exp(-1j*ks)[:,None,None]*T.T+M
E,Q=np.linalg.eigh(H)
# local density matrix rho_ij = <c_i^dag c_j>
occ=(E<0)
rho=np.einsum('kim,kjm,km->ij',Q.conj(),Q,occ)/N
print("local <c_i^dag c_j>:\n",rho)
W=[t for t in d['H4_normal_ordered_over_absT00'] if t[0]==[n,n+1]][0][2]
print("two-body R0R1 coef",W)
f=abs(W*rho[0,1]); print("Fock on-site mixing per t^2 |2W<c0^dag c1>|-ish:",f, " T01,T10:",T[0,1],T[1,0], "T11",T[1,1])
print("t where Fock mixing = |T10| :",np.sqrt(abs(T[1,0])/f), " = |T11|:",np.sqrt(abs(T[1,1])/f))
