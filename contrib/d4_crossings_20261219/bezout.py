"""Two positive Bezout blocks per channel, with only a ground-root enclosure."""
from flint import arb, arb_poly, arb_mat, ctx, fmpq
from cross import path, frame, intervals, transfer, signs


def ground(rows,scale):
    """Bisection and Newton give hints. The final tests certify the bracket."""
    def below(t):
        return all(D(t)>0 and a(t)<0 for D,a,V in rows)
    lo,hi=arb(-scale),arb(scale)
    assert below(lo)
    for _ in range(60):
        t=(lo+hi)/2
        if below(t):
            lo=t
        else:
            hi=t
    p=rows[-1][0]
    dp=p.derivative()
    for _ in range(ctx.prec.bit_length()):
        t=(t-p(t)/dp(t)).mid()
    z=arb(t,arb(scale)*arb(2)**(-ctx.prec*3//4))
    assert below(z.lower()) and p(z.upper())<0 and not dp(z).contains(0)
    return z


def quotient(p,a,b):
    # (p(x+a) - p(a+b))/(x-b)
    return arb_poly(p.coeffs())(arb_poly([a,1]))//arb_poly([-b,1])


def matrix(q):
    """Coefficient matrix of (q(-x)q(-y)-q(x)q(y))/(x+y)."""
    m=q.degree()
    H=arb_mat(m,m)
    for i in reversed(range(m)):
        for j in range(i%2,m,2):
            H[i,j]=-2*q[i+1]*q[j]
            if i+1<m and j:
                H[i,j]-=H[i+1,j-1]
    assert H.overlaps(H.transpose())
    return H


def kernel(n,h,m,field=0,*,wall_gap=1,wall_weight=0):
    assert h[0]*h[3]!=h[1]*h[2] and wall_gap>=0
    rows=path(n,h,m,field)
    rev=path(n,h,m,field,True)
    D=rows[-1][0]
    assert D==rev[0][0] and D.degree()==2*n+2
    z=ground(rows,1+abs(m)+n*abs(field)+2*sum(abs(i) for i in h))
    u=[v(z)/rev[0][1](z) for v in rev[0][2]]
    assert 1+u[0]>0
    W,T=frame(n,h,z,rev,u)
    def channel(g):
        b=arb(g)/2
        a=z-b
        q=quotient(D,a,b)
        H=matrix(q)
        def terminal(row,M):
            _,A,V=row
            p=2*A(z)/D.derivative()(z)
            assert p>0
            U=arb_mat([[p*M[i,j] for i in range(n+1)] for j in range(1,n+1)])
            Z=[quotient(v,a,b) for v in V]
            return U*arb_mat([[v[i] for i in range(q.degree())] for v in Z])
        L=terminal(rev[0],W)
        R=terminal(rows[-1],T)
        out=arb_mat(n,n)
        for parity in (0,1):
            ix=range(parity,q.degree(),2)
            G=arb_mat([[H[i,j] for j in ix] for i in ix])
            def pick(C):
                return arb_mat([[C[i,j] for i in range(n)] for j in ix])
            out+=pick(R).transpose()*G.solve(pick(L))
        return out
    B=channel(0)
    if wall_weight:
        B+=channel(wall_gap)*wall_weight
    return B,z


def repeated(n):
    """Independent powers, projecting with the square-free annihilator."""
    from direct import powers, coefficients, block, mixed
    h=(4,2,6,8)
    p,cols=powers(n,h,0,0)
    gcd=p.gcd(p.derivative())
    assert gcd.degree()>0
    values=intervals(p//gcd)
    cs=[coefficients(p//gcd,t) for t in values]
    weight=block(cols,0,0,cs[0])[0,0]
    assert weight>0
    L=mixed(0,n,cols,cs)
    R=mixed(n,n,cols,cs)
    y=[t-values[0] for t in values[1:]]
    D=arb_mat([[1/(u+v)-fmpq(3,2)/(u+v+1) for u in y] for v in y])
    ref=R*D*L.transpose()/(weight*weight)
    B,z=kernel(n,h,0,wall_weight=fmpq(-3,2))
    assert z.overlaps(values[0]) and B.overlaps(ref)
    assert max(float(v.rad()) for v in B.entries()+ref.entries())<1.e-60
    assert B.det().contains(0) and any(not v.contains(0) for v in B.entries())
    print("n",n,"repeated excited root, square-free Clifford powers agree")


def run():
    import ten,twelve,one_twelve
    from tilt import exterior
    ctx.prec=1024
    for n in (2,4,6):
        repeated(n)
    ctx.prec=1792
    for n,case in [(10,ten),(12,twelve),(12,one_twelve)]:
        F=getattr(case,"FIELD",0)
        args=(n,case.H,case.M,F)
        kw=dict(wall_gap=case.G,wall_weight=case.WEIGHT)
        B,z=kernel(*args,**kw)
        A,e=transfer(*args,**kw)
        assert z.overlaps(e) and B.overlaps(A)
        C=B*case.Q
        if hasattr(case,"TAU"):
            u,v=exterior(*args,z)
            C+=u*v.transpose()*case.TAU
        s=signs(C,case.POINTS)
        assert all(x*y<0 for x,y in zip(s,s[1:]))
        print(case.__name__,"residues agree, signs"," ".join("+" if v>0 else "-" for v in s))


if __name__=="__main__":
    run()
