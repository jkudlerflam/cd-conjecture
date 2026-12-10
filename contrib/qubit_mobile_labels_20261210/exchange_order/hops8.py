"""Order-8 one-body hops (N=1 sector) and the q=1/3 exchange element at one large L (order-8 only)."""
import sys, json
import numpy as np
from fractions import Fraction
from micro import default_jets
from effective import heff
from classify import bits, mi
q=int(sys.argv[1]); L=int(sys.argv[2]); m=4 if q==1 else 3
w,h,A,B,info=heff(L,default_jets(q),8,check_quadratic=False)
pos={int(s):i for i,s in enumerate(w)}; nn=np.array([bin(int(s)).count('1') for s in w])
M=h[2]; i0=pos[1]
hops={mi(bits(w[r],L)[0],L):M[r,i0].real for r in np.flatnonzero(nn==1) if abs(M[r,i0])>1e-9}
fr=lambda x:str(Fraction(x).limit_denominator(3000))
ex=M[pos[(1<<1)|(1<<8)] if q==1 else pos[(1<<2)|(1<<9)], pos[1|(1<<5)]]
e_res={a:sum(v for r,v in hops.items() if r!=0 and r%m==a) for a in range(m)}
out=dict(q=q,L=L,hops={str(k):fr(v) for k,v in sorted(hops.items())},exchange=fr(ex.real),residue_parts_at_k0={str(a):fr(v) for a,v in e_res.items()})
print(out); json.dump(out,open(f'hops8_q{q}_L{L}.json','w'),indent=1)
