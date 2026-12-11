import json,sys,numpy as np
D='/home/user/cd-conjecture/contrib/d8_chiral_stability_20261211/nscaling/data/'
n,e=int(sys.argv[1]),int(sys.argv[2])
f=json.load(open(D+f'fermi_chiral_n{n}_e{e}_bpi_3.json'))
m=json.load(open(D+'model_chiralrail_n%d%s.json'%(n,'' if n<4 else '_arb')))
T=np.array([[float(x) for x in r] for r in m['T_over_absT00_str']]);u=10.0**-e;chi=float(f['chi_over_absT00'])
M=u*np.eye(n)+1j*chi*(np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1))
N=2*10**6
k=2*np.pi*(np.arange(N)+0.5)/N-np.pi
Hs=np.exp(1j*k)[:,None,None]*T+M+np.exp(-1j*k)[:,None,None]*T.T
E,Q=np.linalg.eigh(Hs)
nk=(np.abs(Q)**2*(E<0)[:,None,:]).sum(2)
occ=(E<0).sum(1)
ch=np.nonzero(np.diff(occ))[0]
print('occupation changes at k=',k[ch],'file k',f['k'])
d=np.abs(np.diff(nk[:,-1]))
idx=np.argsort(d)[-8:]
print('largest jumps in n_last(k):',[(k[i],d[i]) for i in idx])
print('occ-1/2', nk.mean(0)-0.5)
