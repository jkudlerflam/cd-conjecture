import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep4/b')
from k4gen import schurP, onebody, addj
L=12
for p1,extra in [(0.1,{}),(0.3,{}),(0.3,dict(v=0.5)),(0.3,dict(v=-0.9))]:
  for al,be in [(1,-1),(1.5,-0.5)]:
    J={0:dict(v=1.),1:dict(a=al,b=be,p=p1,**extra),2:{}}
    P,S=schurP(L,J,2); ct,_=onebody(L,P,S[2]); addj(J,2,{k:(v.real if k in('s','u') else v) for k,v in ct.items()})
    P,S=schurP(L,J,2); w=np.linalg.eigvalsh((S[2]+S[2].conj().T)/2)
    print(p1,extra,al,be,'S2 min eig %.6f  #neg %d  #(|w|<1e-9) %d'%(w.min(),(w<-1e-9).sum(),(abs(w)<1e-9).sum()))
