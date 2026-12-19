"""Exact check of the radius-three, 5% / 20% joint lower certificate."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import json

tol=F(1,20)
eps=F(1,5)
lo,hi=F(94,100),F(257,100)
affine={1:(F(931,1000),F(1125,1000)),-1:(-F(276,1000),F(1303,1000))}


def chord_checks():
    # atanh(1/3) and a geometric tail
    l=sum(F(2,(2*i+1)*3**(2*i+1)) for i in range(9))
    u=l+F(2,19*3**19)*F(9,8)
    assert 1/u>F(1442,1000)
    for k in [94,257]:
        t=F(k,100)
        # (t/2)coth(t log(2)/2) <= b iff 2^t >= (2b+t)/(2b-t).
        b=F(1316,1000)+F(1915,10000)*t
        assert 2*b>t and (2**k)>((2*b+t)/(2*b-t))**100
        for h,(m,n) in affine.items():
            w=m*t+n
            assert w>0 and (w*l)**200>F(2)**(h*k)


def det(a):
    return a[0]*a[3]-a[1]*a[2]


def span(a):
    return [det([x*(1+tol*t) for x,t in zip(a,g)]) for g in product([-1,1],repeat=4)]


def trace_checks(c,d):
    low=high=False
    for aa,bb in zip(c,d):
        x,y=span(aa),span(bb)
        if min(x)>0 and max(y)>0 and (min(x)/max(y))**50>2**94:
            low=True
        if min(y)>0 and max(x)>0 and (max(x)/min(y))**50<2**257:
            high=True
    assert low and high


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def prod(x,y):
    return [a*b for a in x for b in y]


def row_check(c,d,signs,tag):
    def sym(a):
        assert a[1]*a[2]>=0
        r=-(a[1]+a[2])/2
        return [-a[0],r,r,-a[3]]
    h,i,v,u,rhs,s=tag
    assert abs(h)==abs(s)==1 and rhs>0
    x,y=(sym(c[i]),sym(d[i])) if h==1 else (sym(d[i]),sym(c[i]))
    # Bound v^t F x F^t v above and test both possible sign products
    # of the components of F^t v for the lower quadratic form.
    upper=dot(prod(v,v),y)+tol*dot(map(abs,prod(v,v)),map(abs,y))
    assert upper>0
    for t in (-1,1):
        a=[w-tol*abs(w)*z for w,z in zip(x,[1,t,t,1])]
        assert a[0]>0 and det(a)>0
        num=dot(prod(u,u),[a[3],-a[1],-a[2],a[0]])
        assert rhs**2*det(a)>=upper*num
    m,n=affine[h]
    g=s*dot(v,u)
    tr=-rhs*m-(g if h==-1 else 0)
    row=[0]+[-s*h*t for t in prod(v,u)]+[g]
    row[1]+=tr
    row[4]+=tr
    return [w*t for w,t in zip(row,signs)],rhs*n


def verify(data):
    c,d=[[[F(x) for row in a for x in row] for a in data[name]]
         for name in ("small","big")]
    assert len(c)==len(d)==18 and len(data["design"])==216
    trace_checks(c,d)
    found=set()
    for pattern,terms in data["dual"]:
        found.add(tuple(pattern))
        sig=[1,*pattern,1]
        row=[F(0)]*6
        rhs=F(0)
        for val,k,*tag in terms:
            assert val>=0
            if k=="bound":
                j,=tag
                a,b=[
                    ([0,1,0,0,1,0],hi),
                    ([0,-1,0,0,-1,0],-lo),
                    ([0,F(1,2),0,0,F(1,2),-1],-F(1442,1000)),
                    ([0,-F(6915,10000),0,0,-F(6915,10000),1],F(1316,1000))
                ][j]
                a=[w*t for w,t in zip(a,sig)]
            elif k=="scale":
                a,b=row_check(c,d,sig,tag)
            else:
                assert k=="ward"
                j,s=tag
                assert abs(s)==1
                z,*xs=data["design"][j]
                assert len(xs)==4
                a=[s-eps]+[-s*w*t-eps*abs(w) for w,t in zip(xs,pattern)]+[0]
                b=s*z+eps*abs(z)
            row=[v+val*y for v,y in zip(row,a)]
            rhs+=val*b
        assert min(row)>0 and rhs<0
        print(pattern,len(terms),float(min(row)),float(rhs))
    assert found==set(product((-1,1),repeat=4))


if __name__=="__main__":
    chord_checks()
    verify(json.loads(Path(__file__).with_name("witness.json").read_text(),parse_float=F))
