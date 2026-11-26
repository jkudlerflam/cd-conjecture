"""One-body anomalous ratio R1(r) = rms|<sp_i sp_j>| / rms|<sm_i sp_j>| over centred pairs (|r - 2s| <= 4)."""
import json,sys,numpy as np
for fn in sys.argv[1:]:
    r=json.load(open(fn)); L=r['L']; o=[]
    for s in (4,8,16,32,64):
        a=[];n=[]
        for k in range(4):
            i=L//2-s-k
            if str(i) not in r['N1']: continue
            N={j:x+1j*y for j,x,y in r['N1'][str(i)]}; A={j:x+1j*y for j,x,y in r['A1'][str(i)]}
            for j in N:
                if abs((j-i)-2*s)<=4: a.append(abs(A[j])**2); n.append(abs(N[j])**2)
        if n: o.append('r=%d:%.4f'%(2*s,np.sqrt(np.mean(a)/np.mean(n))))
    print(fn.split('/')[-1],' '.join(o))
