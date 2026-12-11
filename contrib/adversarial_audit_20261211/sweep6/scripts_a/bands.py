import json,sys,numpy as np, mpmath as mp
mp.mp.dps=60
d=json.load(open(sys.argv[1])); n=d['n']
T=np.array([[float(x) for x in r] for r in d['T_over_absT00_str']]); u=d['u_over_absT00']; chi=d['chi_over_absT00']
M=np.eye(n)*u+0j
for i in range(n-1): M[i,i+1]=1j*chi; M[i+1,i]=-1j*chi
print("T=",T,"u",u,"chi",chi)
for k in np.linspace(-np.pi,np.pi,13):
    H=np.exp(1j*k)*T+np.exp(-1j*k)*T.T+M
    print("%.3f"%k, np.linalg.eigvalsh(H))
