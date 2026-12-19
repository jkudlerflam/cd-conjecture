"""Independent finite-matrix implementation for the asymmetric walk certificates."""
from collections import defaultdict
from flint import arb,arb_mat,fmpq,fmpz_poly,ctx
from cross import intervals,signs,transfer


def multiply(H,n,h,m,field):
    """Apply the literal walk on the left of each Clifford word."""
    W=defaultdict(int)
    for (j,s,w),x in H.items():
        W[j,s,w]+=x*((-1 if s else 1)*m+field*(2*j-n))
        for step in (1,-1):
            k=j+step
            if not 0<=k<=n:
                continue
            mask=1<<min(j,k)
            W[k,s,w]+=x*h[3*s]
            odd=((mask-1)&w).bit_count()%2
            change=2*(1-s)+s if step>0 else 2*s+1-s
            W[k,1-s,w^mask]+=(-x if odd else x)*h[change]
    return {key:v for key,v in W.items() if v}


def powers(n,h,m,field):
    # Each normalized trace is divided by the dimension of the data.
    size=2*(n+1)
    trace=[0]*(size+1)
    cols={}
    for i in range(size):
        a,b=divmod(i,2)
        u={(a,b,0):1}
        for k in range(size+1):
            trace[k]+=u.get((a,b,0),0)
            if i in (0,1,size-2,size-1) and k<size:
                cols[i,k]={r:x for r,x in u.items() if r[0] in (0,n)}
            if k<size:
                u=multiply(u,n,h,m,field)
    assert trace[0]==size
    # Newton identities from these traces, no terminal Schur coefficients.
    p=[1]
    for k in range(1,size+1):
        c=-sum(p[k-j]*trace[j] for j in range(1,k+1))
        assert c%k==0
        p.append(c//k)
    p=fmpz_poly(p[::-1])
    # Check annihilation on both initial site species. The hopping is invertible.
    for s in range(2):
        v={}
        for k in range(size,-1,-1):
            v=multiply(v,n,h,m,field)
            v[0,s,0]=v.get((0,s,0),0)+int(p[k])
        assert all(t==0 for t in v.values())
    return p,cols


def coefficients(p,x):
    # Synthetic division by the simple root x.
    a=arb(1)
    c=[a]
    for j in range(p.degree()-1,0,-1):
        a=a*x+int(p[j])
        c.append(a)
    d=p.derivative()(x)
    return [q/d for q in c[::-1]]


def block(cols,i,t,c):
    u=defaultdict(arb)
    for k,a in enumerate(c):
        for (j,s,w),x in cols[i,k].items():
            if j==t:
                u[s,w]+=x*a
    return u


def mixed(t,n,cols,cs):
    v=block(cols,0,t,cs[0])
    out=[]
    # Matrix of trace functionals for V^dagger Pe (Y_c/i) V on alpha_i.
    for j in range(n):
        q=1<<j
        line={}
        for b in range(2):
            for a in range(2):
                for mask in [0]+[1<<k for k in range(n)]:
                    entry=arb(0)
                    for (s,w),u in v.items():
                        if s!=a:
                            continue
                        z=w^q^mask
                        r=v.get((1-b,z))
                        if r is None:
                            continue
                        parity=(w>>(j+1)).bit_count()+(z&(mask-1)).bit_count()*(mask!=0)
                        entry+=(-1)**(parity+1-b)*u*r
                    line[a,b,mask]=entry
        out.append(line)
    data=[[] for _ in range(n)]
    for c in cs[1:]:
        raw={}
        for b in range(2):
            W=block(cols,2*t+b,t,c)
            for (a,w),q in W.items():
                assert w.bit_count()<=1
                raw[a,b,w]=q
        for r,line in enumerate(out):
            data[r].append(sum(line[k]*x for k,x in raw.items()))
    return arb_mat(data)


def direct(n,h,m,field=0,*,wall_gap=1,wall_weight=0):
    p,cols=powers(n,h,m,field)
    vals=intervals(p)
    cs=[coefficients(p,t) for t in vals]
    P=block(cols,0,0,cs[0])
    q=P[0,0]
    assert q>0
    A=mixed(0,n,cols,cs)
    B=mixed(n,n,cols,cs)
    D=arb_mat([[1/(x+y-2*vals[0]) for x in vals[1:]] for y in vals[1:]])
    if wall_weight:
        D+=arb_mat([[wall_weight/(x+y-2*vals[0]+wall_gap) for x in vals[1:]]
                    for y in vals[1:]])
    return B*D*A.transpose()/(q*q)


def test(n,h,m,field,points):
    B=direct(n,h,m,field)
    M,z=transfer(n,h,m,field)
    assert B.overlaps(M)
    vals=signs(B,points)
    assert all(a*b<0 for a,b in zip(vals,vals[1:]))
    print("n",n,"overlap yes  direct signs"," ".join("+" if a>0 else "-" for a in vals))


if __name__=="__main__":
    ctx.prec=640
    test(2,(2,4,-6,6),-5,0,[0,2])
    test(4,(33,32,-23,48),-13,0,[0,1,10])
    test(6,(-20000000000,7826249168,-5599655222,-7981167038),
         11302450210,0,[0,.5,2,100])
    test(8,(1526091999276625754690,431261877792355850096,
            -695611909834955363208,938420462749198644924),
         347022230954371541878,5544656555893564057,[0,fmpq(2,5),1,fmpq(5,2),20])
