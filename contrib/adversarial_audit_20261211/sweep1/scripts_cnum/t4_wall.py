import numpy as np
T=np.array([[-1.0,-1.227367585451473167858711692666558366775e-3],[-3.667144541114009494561734830722773841673e-4,-8.391371988436130405918292173359355933958e-7]])
u=-5.282721299953968e-15
def h(k): return np.exp(1j*k)*T+np.exp(-1j*k)*T.T+u*np.eye(2)
for k0 in (0.809417375509, 2.33217528746, np.pi/2):
  for dk in (0, 1e-6,1e-4,1e-2,-1e-2):
    print(k0+dk, np.linalg.eigvalsh(h(k0+dk)))
ks=np.linspace(-np.pi,np.pi,400001)
E=np.array([np.linalg.eigvalsh(h(k)) for k in ks[::4]])
s=np.sign(E); print("sign changes band0", np.sum(s[1:,0]!=s[:-1,0]), "band1", np.sum(s[1:,1]!=s[:-1,1]))
print("min|E| per band", np.abs(E).min(0))
