import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep4/b')
from k4gen import schurP, onebody, addj, popc, gaps
L=12; p1=0.1
J={0:dict(v=1.),1:dict(a=1,b=-1,p=p1),2:{}}
P,S=schurP(L,J,2); ct,_=onebody(L,P,S[2]); addj(J,2,{k:(v.real if k in('s','u') else v) for k,v in ct.items()})
P,S=schurP(L,J,2); S2=S[2]; ix={int(s):i for i,s in enumerate(P)}
print('ct',ct)
for g in range(2,7): print('N=2 gap',g,'diag',S2[ix[1|1<<g],ix[1|1<<g]].real)
w,V=np.linalg.eigh(S2); v=V[:,0]
Ns=np.array([popc(int(s)) for s in P])
print('min eig',w[0],'N weights',[round(float((abs(v[Ns==n])**2).sum()),4) for n in range(0,6)])
# largest N-changing elements
big=[(abs(S2[i,j]),int(P[i]),int(P[j])) for i in range(len(P)) for j in range(len(P)) if Ns[i]!=Ns[j] and abs(S2[i,j])>1e-12]
big.sort(reverse=True); print([(round(a,5),bin(x),bin(y)) for a,x,y in big[:6]])
