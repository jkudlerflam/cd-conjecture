"""Independent local checks of the finite one-sided guard rotation."""
from itertools import product
import numpy as np


def intervals(size):
    tally=np.zeros(size,dtype=int)
    inside=np.zeros(size-1,dtype=int)
    pieces=[]
    for j in range(size-15):
        if (j==0):
            lengths=range(16,32)
        elif j>=16:
            lengths=[16] if j+32<=size else [size-j]
        else:
            continue
        for l in lengths:
            pieces.append((j,j+l))
    for j,b in pieces:
        assert 16<=b-j<=31
        tally[j:b]+=1
        inside[j:b-1]+=1
    assert min(tally)==max(tally)==16 and min(inside)>=15
    for s in range(16):
        ends=[0]+[a for a in range(16,size-15) if a%16==s]+[size]
        for pair in zip(ends,ends[1:]):
            assert pair in pieces


def edge(k):
    r=.8
    c=1/(1+r)
    letters=["".join(x) for x in product("AB",repeat=k)]
    idx={x:i for i,x in enumerate(letters)}
    rows=[(x,j) for x in letters for j in range(k-1) if x[j:j+2]!="AA"]
    rid={z:i for i,z in enumerate(rows)}
    n=len(rows)
    M=np.zeros((n,len(letters)-1))
    # Multiply the two charged entries by the square root of [1 -r; -r 1].
    a=(np.sqrt(1+r)+np.sqrt(1-r))/2
    b=(np.sqrt(1-r)-np.sqrt(1+r))/2
    def fill(row,x,j,v):
        if x[j:j+2]=="BB":
            row[rid[x,j]]+=v
            return
        y=x[:j]+x[j:j+2][::-1]+x[j+2:]
        row[rid[x,j]]+=a*v
        row[rid[y,j]]+=b*v
    for x,j in rows:
        fill(M[:,idx[x]-1],x,j,1)
    all_a=np.zeros(n)
    for j in range(k-1):
        for u,d in (("BA",c),("AB",-c)):
            fill(all_a,"A"*j+u+"A"*(k-j-2),j,d)
    cols={}
    # Use all regular one-hole words independently, omitting the interior
    # A0A columns of the second fast map as in the proof.
    for x in letters:
        for j in range(k):
            if x[j]!="A":
                continue
            y=x[:j]+"0"+x[j+1:]
            if any(u in y for u in ["AB","BA","BB"]):
                continue
            if y[j:j+2]=="0A":
                v=np.zeros(n)
                fill(v,y[:j]+"BB"+y[j+2:],j,1)
                cols[y]=v
            if j and y[j-1:j+1]=="A0" and y[j-1:j+2]!="A0A":
                v=np.zeros(n)
                assert y not in cols
                fill(v,y[:j-1]+"BA"+y[j+1:],j-1,1)
                cols[y]=v
    # Build the projected target and check all singular directions.
    Q=np.linalg.qr(M,mode="reduced")[0]
    T=np.array(list(cols.values())+[all_a]).T
    V=T-Q@(Q.T@T)
    if k==2:
        assert np.linalg.norm(V)<1.e-12
        return
    J=list(cols).index("A"*(k-1)+"0")
    W=V[:,:-1]
    lam=-(W[:,J]@V[:,-1])/(W[:,J]@W[:,J])
    u=V[:,-1]+lam*W[:,J]
    s=2*c*(k-2)-(10/3)*(1-2.**(2-k))/(1+2.**(2-k))
    assert np.linalg.norm(W.T@u)<1.e-11 and abs(u@u-s)<1.e-11
    lower=np.linalg.eigvalsh(W.T@W).min()
    assert lower>.06
    print(k,len(cols),"fast minimum %.8f lambda %.8f residual %.8f"%(lower,lam,s))


if __name__=="__main__":
    for m in range(65,400):
        intervals(m)
    print("all edge and adjacent-pair coverages at lengths 65 through 399")
    for k in range(2,9):
        edge(k)
