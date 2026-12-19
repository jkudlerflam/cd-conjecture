"""Terminal ranks, common missing direction and both exterior overlaps."""
from flint import ctx, arb, fmpz_mat
from cross import path, frame, col


def axes(h):
    u,v,w,r=h
    return ((u*u+w*w-v*v-r*r)//2, u*v+w*r,
            (u*u+v*v-w*w-r*r)//2, u*w+v*r)


def check(n,h,m,F,back):
    rows=path(n,h,m,F,back)
    D,A,V=rows[0 if back else -1]
    C=fmpz_mat([[v[j] for j in range(2*n+1)] for v in V])
    assert C.rank()==n+int(m!=0)
    if not m:
        az,ax,bz,bx=axes(h)
        t=[ax**(n-i-1)*bx**i for i in range(n)]
        s=[-t[0]*ax]+[a*az for a in t] if back else [-t[-1]*bx]+[a*bz for a in t]
        assert any(s) and (fmpz_mat([s])*C).is_zero()
    return rows


def check_frame(n,h,F):
    rev=check(n,h,0,F,True)
    D,A,V=rev[0]
    roots=sorted([(t.real,k) for t,k in D.complex_roots()],key=lambda r:float(r[0]))
    z,k=roots[0]
    assert k==1 and all(z<w for w,l in roots[1:])
    hist=[]
    p=2*A(z)/D.derivative()(z)
    assert p>0
    W,T=frame(n,h,z,rev,[v(z)/A(z) for v in V],history=hist)
    az,ax,bz,bx=axes(h)
    t=[ax**(n-i-1)*bx**i for i in range(n)]
    s=col([-t[0]*ax]+[a*az for a in t])
    d=W.transpose()*s
    assert d[0,0].contains(0)
    for j,(wt,M) in enumerate(hist):
        if j:
            s[0,0]=-t[j-1]*bx
            s[j,0]=t[j-1]*bz
        assert (M*d).overlaps(s)
    assert (p*sum(w for w,T in hist)-1).contains(0)
    for index,skip,target in ((1,0,t[0]*bz),(n,n,t[-1]*az)):
        u=col([arb(0)]+[p*sum(w*T[index,i] for j,(w,T) in enumerate(hist)
                              if j!=skip) for i in range(1,n+1)])
        v=(u.transpose()*d)[0,0]
        assert (v-(1-p*hist[skip][0])*target).contains(0)
        assert v.contains(0)==(target==0)
    return sum(k>1 for t,k in roots)


def run():
    ctx.prec=768
    hops=[(4,2,6,8),(4,2,2,6),(8,4,2,-4),(8,2,4,-4),
          (6,10,8,0),(6,8,10,0),(2,8,-4,2)]
    count=tests=repeats=0
    for n in (2,4,6):
        for h in hops:
            for F in (0,1):
                for m in (0,3):
                    for back in (False,True):
                        check(n,h,m,F,back)
                        count+=1
                repeats+=check_frame(n,h,F)
                tests+=1
    assert repeats>0
    print(count,"exact polynomial ranks and all mass-zero null vectors")
    print(tests,"ground frames and both exterior overlaps")
    print(repeats,"repeated excited roots across these frame tests")


if __name__=="__main__":
    run()
