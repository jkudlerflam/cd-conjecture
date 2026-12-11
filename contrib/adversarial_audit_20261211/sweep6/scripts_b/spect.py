import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep6/b')
from core import *
L=int(sys.argv[1]); q,js=G['q3']; m=3; N=7
H0=Hdefault(L,q,N); a=nested(H0); P4=a['P4']
H=[h.copy() for h in H0]
for (k,amp,lo,hi,i,o) in js: H[k]=(H[k]+pat(L,amp,lo,hi,i,o)).tocsr()
b=nested(H); D7=b['F'][3]-a['F'][3]; ix={int(s):i for i,s in enumerate(P4)}
st=lambda l: sum(1<<(j%L) for j in l)
for hop in (1,2,4):
  row=[]
  for d in range(-(L//2)+1,L//2+1):
    s0=st([0,d]); s1=st([hop,d])
    if d in (0,hop) or s0 not in ix or s1 not in ix: continue
    row.append((d,round(D7[ix[s1],ix[s0]].real,4)))
  print('hop 0->%d with spectator at d:'%hop,row,' bare N=1: %.4f'%D7[ix[st([hop])],ix[1]].real)
