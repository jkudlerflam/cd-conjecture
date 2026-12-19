"""Four separated windows of both staggered P2 and P3 quadratures."""
import sys
import numpy as np
from mixed import Z,MAT,add,step_right,main


def sweep(m,base,start,end,W,left):
    step=1 if left else -1
    order=range(start,end) if left else range(start-1,end-1,-1)
    rows=[{} for _ in range(4*len(W))]
    queue={}
    for i in order:
        def move(row,ch="I",parity=0):
            if left:
                return Z._transfer(m,i,row,parity,MAT[ch])[0]
            return step_right(m,i,(row,parity),MAT[ch])[0]

        rows=[move(row) if row else {} for row in rows]
        live={}
        for j,(half,last) in queue.items():
            d=abs(i-j)
            if d>=2:
                b=min(i,j)
                weight=(W[:,b+1]+W[:,b+d-1])*(.25*(-1)**int(b))
                real,imag=(0,1) if d==2 else (3,2)
                if np.any(weight):
                    for r,op,t,s in [(0,"X",real,1),(1,"Y",real,-1),
                                     (0,"Y",imag,1),(1,"X",imag,1)]:
                        value=move(half[r],op,1)
                        for k in np.flatnonzero(weight):
                            add(rows[4*k+t],value,s*weight[k])
            if d<last:
                live[j]=(tuple(move(row,"I",1) for row in half),last)
        last=0
        for d in (2,3):
            j=i+step*d
            if j in order:
                b=min(i,j)
                if np.any(W[:,b+1]+W[:,b+d-1]):
                    last=d
        if last:
            live[i]=(tuple(move(base,ch) for ch in "XY"),last)
        queue=live
        base=move(base)
    assert not queue
    return [base]+rows


if __name__=="__main__":
    main(*sys.argv[1:],sweeper=sweep,width=2,
         probes=("B2","K2","B3","K3"),suffix="spans")
