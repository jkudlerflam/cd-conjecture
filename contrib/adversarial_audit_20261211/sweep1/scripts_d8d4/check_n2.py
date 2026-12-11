import json, numpy as np, itertools
from itertools import combinations
D=json.load(open('/home/user/cd-conjecture/contrib/d8_rg_matching_20261211/numerics/model_n2.json'))
T=np.array(D['T_over_absT00']); u=D['u_over_absT00']; chi=D['chi_over_u']*u
J=np.array([[0,1],[-1,0]])
h=lambda k: np.exp(1j*k)*T+np.exp(-1j*k)*T.T+u*np.eye(2)+1j*chi*J
# Fermi points via det-free eigen scan, fine grid
ks=np.linspace(-np.pi,np.pi,2000001)
H=np.exp(1j*ks)[:,None,None]*T+np.exp(-1j*ks)[:,None,None]*T.T+u*np.eye(2)+1j*chi*J
e=np.linalg.eigvalsh(H)
fp=[]
for b in range(2):
    s=np.sign(e[:,b]); idx=np.where(s[1:]!=s[:-1])[0]
    for i in idx:
        k0=ks[i]-e[i,b]*(ks[i+1]-ks[i])/(e[i+1,b]-e[i,b]); v=(e[i+1,b]-e[i,b])/(ks[i+1]-ks[i]); fp.append((k0,v,b))
fp.sort(); print('FP',[(round(k,6),'%.4e'%v) for k,v,b in fp])
kk=[f[0] for f in fp]; w=lambda x:(x+np.pi)%(2*np.pi)-np.pi
sums=[(w(kk[i]+kk[j]),(i,j)) for i in range(4) for j in range(i,4)]
g=sorted((abs(w(a[0]-b[0])),a[1],b[1]) for a,b in combinations(sums,2)); print('pairsum gaps',g[:3])
# TR check: spectrum of h(-k) vs h(k)
print('asym max',np.abs(np.linalg.eigvalsh(h(0.4))-np.linalg.eigvalsh(h(-0.4))).max())
# same with chi=0
h0=lambda k: np.exp(1j*k)*T+np.exp(-1j*k)*T.T+u*np.eye(2)
print('asym chi=0',np.abs(np.linalg.eigvalsh(h0(0.4))-np.linalg.eigvalsh(h0(-0.4))).max())
# rebuild H4 from normal ordered list with own JW (b0 most significant)
nm=4; dim=16
def ann(p):
    m=np.zeros((dim,dim))
    for col in range(dim):
        bits=[(col>>(nm-1-q))&1 for q in range(nm)]
        if bits[p]:
            nb=bits.copy(); nb[p]=0; m[int(''.join(map(str,nb)),2),col]=(-1)**sum(bits[:p])
    return m
c=[ann(p) for p in range(4)]; cd=[x.T for x in c]
R=np.zeros((dim,dim))
for S,Sp,coef in D['H4_normal_ordered_over_absT00']:
    op=np.eye(dim)
    for s in S: op=op@cd[s]
    for s in reversed(Sp): op=op@c[s]
    R+=coef*op
H4=np.array(D['H4_over_absT00'])
print('rebuild maxdiff',np.abs(R-H4).max(), 'rel',np.abs(R-H4).max()/np.abs(H4).max())
n=[cd[i]@c[i] for i in range(4)]
# parity structure on right cell
par=n[2]+n[3]-2*n[2]@n[3]
print('diag H4 - scalar by occupancy:'); 
for i in range(16): print(format(i,'04b'), '%.4f'%(H4[i,i]-H4[0,0]))
