import json,numpy as np,mpmath as mp
mp.mp.dps=40
D='/home/user/cd-conjecture/contrib/d8_chiral_stability_20261211/nscaling/data/'
f=json.load(open(D+'fermi_chiral_n2_e6_bpi_3.json'));m=json.load(open(D+'model_chiralrail_n2.json'))
n=2;T=mp.matrix([[mp.mpf(x) for x in r] for r in m['T_over_absT00_str']]);u=mp.mpf(10)**-6;chi=mp.mpf(f['chi_over_absT00'])
M=mp.matrix(n,n)
for i in range(n):
    M[i,i]=u
    if i+1<n: M[i,i+1]=1j*chi; M[i+1,i]=-1j*chi
print(M)
H=lambda k: mp.expj(k)*T+M+mp.expj(-k)*T.T
print(H(mp.mpf('0.3')))
print(f['k'],f['u_over_absT00'],chi)
