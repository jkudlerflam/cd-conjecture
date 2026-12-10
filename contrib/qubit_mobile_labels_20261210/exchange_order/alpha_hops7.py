"""Order-7 one-body hops induced by alpha (order-3 pair jet, breaks the N-parity grading)."""
import sys, json
import numpy as np
from fractions import Fraction
from micro import default_jets
from effective import heff
from classify import bits, mi
q=int(sys.argv[1]); L=int(sys.argv[2]); m=4 if q==1 else 3
out={}
for al in (1.0, 1j):
    w,h,A,B,info=heff(L,default_jets(q,alpha=al),7,check_quadratic=False)
    pos={int(s):i for i,s in enumerate(w)}; nn=np.array([bin(int(s)).count('1') for s in w])
    M=h[1]; i0=pos[1]
    hops={mi(bits(w[r],L)[0],L):complex(M[r,i0]) for r in np.flatnonzero(nn==1) if abs(M[r,i0])>1e-9}
    out[str(al)]={str(k):[v.real,v.imag] for k,v in sorted(hops.items())}
    print(q,al,{k:np.round(v,6) for k,v in sorted(hops.items())})
json.dump(out,open(f'alpha_hops7_q{q}.json','w'),indent=1)
