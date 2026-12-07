"""Interval obstruction at the eight-bit carrier pole with purely imaginary swaps.

The fields and the two imaginary amplitudes are arbitrary. The first three
ordered coefficients already forbid ten unit roots of the degree-ten
compressed Bloch polynomial. All paths, projections and traces use Arb.
"""
import argparse
import json
from pathlib import Path

from flint import acb, acb_mat, arb as A, arb_mat as Mat, ctx


def projected_matrices(n=8):
    size = n+1
    theta = A.pi() / (n+2)
    ev = [2*((u+1)*theta).cos() for u in range(size)]
    res = [[2*((u+1)*theta).sin()*((u+1)*(r+1)*theta).sin()/(n+2)
            for r in range(size)] for u in range(size)]
    slopes = Mat([[v*v for v in row] for row in res])
    const = Mat(size, size, [
        2*res[u][r]*sum(res[v][r]/(ev[u]-ev[v]) for v in range(size) if v!=u)
        for u in range(size) for r in range(size)])

    # The (0,0) contribution is handled analytically. The other denominators
    # are strictly positive even at the zero-gap limiting mass.
    inv = [[A(0) if u==v==0 else 1/(2*ev[0]-ev[u]-ev[v])
            for v in range(size)] for u in range(size)]
    k1, k2, k3 = [Mat([[t**j for t in row] for row in inv]) for j in (1,2,3)]
    at, bt = slopes.transpose(), const.transpose()
    g = 2*at*k3*slopes + at*k2*const + bt*k2*slopes + bt*k1*const
    regular = Mat(n,n,[-g[n-i,j] for i in range(n) for j in range(n)])

    axes = [[slopes[0,i],const[0,n-i],const[0,i]] for i in range(n)]
    # Nullspace of the three columns. The five free rows are an identity
    # matrix; the same congruence transforms every microscopic generator.
    pivot = [2,4,6]
    free = [i for i in range(n) if i not in pivot]
    minor = Mat([axes[i] for i in pivot]).transpose()
    assert not minor.det().contains(0)
    top = minor.solve(-Mat([axes[i] for i in free]).transpose())
    q = Mat(n,len(free),[top[pivot.index(i),j] if i in pivot else
                         int(i==free[j]) for i in range(n) for j in range(len(free))])
    assert all(v.contains(0) for v in (q.transpose()*Mat(axes)).entries())
    weights = [2*((j+1)*theta).sin()**2/(n+2) for j in range(size)]
    p = [sum(weights[i+1:]) for i in range(n)]
    eye = Mat(n,n,[int(i==j) for i in range(n) for j in range(n)])
    field = Mat(n,n,[p[i] if i==j else 0 for i in range(n) for j in range(n)])
    left = Mat(n,n,[p[j] if j==i+1 else 0 for i in range(n) for j in range(n)])
    right = Mat(n,n,[1-p[i] if j==i+1 else 0 for i in range(n) for j in range(n)])
    operands = [regular,eye,field,left-left.transpose(),right-right.transpose()]
    return [q.transpose()*m*q for m in operands], minor.det()


def tr(*matrices):
    product = matrices[0]
    for m in matrices[1:]:
        product = product*m
    return product.trace()


def coefficients(t, c0, c1, bs, br):
    solve = t.inv()
    skew, right = solve*bs, solve*br
    field, common = solve*c1, solve*c0
    sk_l,sk_r,fi_eta,fi_mu = map(tr,(skew,right,field,common))
    u,v = (skew-right*(sk_l/sk_r))/100000, right/sk_r
    h,w = (field-common*(fi_eta/fi_mu))/100000, common/fi_mu
    y = -solve*t.transpose()
    for m, exact in ((u,0),(v,1),(h,0),(w,1)):
        assert tr(m).contains(exact)

    def quadratic(a,b):
        return [-tr(a,a)/2, -tr(a,b), (1-tr(b,b))/2]

    # Put X=S-iF where S=sigma*u+l*v and F=phi*h+m*w. The rotated
    # determinant is det(I+r X+r^2 Y). Returns the needed coefficients
    # of its second coefficient and the real part of its third.
    ytrace = tr(y)
    mixed = [tr(u,h),tr(u,w),tr(v,h),tr(v,w)-1]
    pure3 = [-tr(u,y),ytrace-tr(v,y),tr(u,u,u)/3,
             tr(u,u,v)-tr(u,u)/2,tr(u,v,v)-tr(u,v),
             (1-3*tr(v,v)+2*tr(v,v,v))/6]
    def mixed3(a,ell):
        return [ell*tr(h,h)/2-tr(a,h,h),
                ell*tr(h,w)+tr(a,h)-tr(a,h,w)-tr(a,w,h),
                ell*(tr(w,w)-1)/2+tr(a,w)-tr(a,w,w)]
    return dict(traces=[sk_l,sk_r,fi_eta,fi_mu], y=ytrace, qs=quadratic(u,v),
                qf=quadratic(h,w), cross=mixed, cubic=pure3,
                mixed_cubic=mixed3(u,0)+mixed3(v,1))


def check_formula(matrices, c, sigma, phi, ell, m):
    # Build det(T+r(S-iF)-r^2 T^t)/det(T) from the original projected
    # generators. Eleven scalar determinants recover all Taylor coefficients.
    t,c0,c1,bs,br = matrices
    alpha,beta,a,b = c['traces']
    im_l,eta = A(sigma)/100000,A(phi)/100000
    im_r,mu = (ell-alpha*im_l)/beta,(m-a*eta)/b
    s,f = im_l*bs+im_r*br,mu*c0+eta*c1
    samples = [A(j)/8 for j in range(-5,6)]
    vals = []
    for r in samples:
        real = t+r*s-r*r*t.transpose()
        val = acb_mat(5,5,[acb(x,-r*y) for x,y in zip(real.entries(),f.entries())]).det()/t.det()
        vals.append([val.real,val.imag])
    coeff = Mat([[r**i for i in range(11)] for r in samples]).solve(Mat(vals))
    basis = [sigma*sigma,sigma*ell,ell*ell]
    q2real = c['y']+sum(coef*x for coef,x in zip(c['qs'],basis))-sum(
        coef*x for coef,x in zip(c['qf'],[phi*phi,phi*m,m*m]))
    q2imag = sum(coef*x for coef,x in zip(c['cross'],[sigma*phi,sigma*m,ell*phi,ell*m]))
    basis3 = [sigma,ell,sigma**3,sigma**2*ell,sigma*ell**2,ell**3]
    basis3 += [v*y for v in (sigma,ell) for y in (phi**2,phi*m,m**2)]
    q3real = sum(coef*x for coef,x in zip(c['cubic']+c['mixed_cubic'],basis3))
    for target, answer in [(coeff[1,0],ell),(coeff[1,1],-m),
                           (coeff[2,0],q2real),(coeff[2,1],q2imag),(coeff[3,0],q3real)]:
        assert (target-answer).contains(0)


def verify(c):
    # Exact conservative decimal enclosures used by the unbounded-variable
    # proof. A strict boolean comparison of Arb balls proves disjointness.
    def bounds(values, pairs):
        for x,(lo,hi) in zip(values,pairs,strict=True):
            assert A(str(lo)) < x < A(str(hi))
    bounds([c['y']],[(-104266,-104263)])
    bounds(c['qs'],[(3684,3685),(-6.2,6.2),(-.019,.019)])
    bounds(c['qf'],[(501,502),(-.59,.59),(-.024,.024)])
    bounds(c['cross'],[(2618,2619),(-2.36,2.36),(-2.54,2.54),(-.035,.035)])
    bounds(c['cubic'],[(-101272,-101270),(-4840,4840),(-218,218),(-8,8),
                       (-.014,.014),(-.00001,.00001)])
    mix_bounds = [87,4,.004,.54,.004,.000034]
    bounds(c['mixed_cubic'],[(-v,v) for v in mix_bounds])

    # |l|,|m| <= 10 is necessary from the trace. For |sigma|<=5 the
    # negative quadratic in phi can first be maximized on the full line.
    low = -104263+3685*25+A('6.2')*50+A('.019')*100
    low += A('.59')**2*100/(4*501)+A('.024')*100
    assert low < -45
    # The imaginary quadratic bound now controls phi, without bounding
    # sigma above: divide by |sigma|>=5 to obtain this constant.
    phi = (A('2.36')*10+(45+A('.035')*100)/5)/(2618-A('2.54')*10/5)
    assert phi < A('.013')
    # The displayed lower quadratic is increasing for |sigma|>=6.
    high = (-104266+3684*36-A('6.2')*60-A('.019')*100
            -502*phi**2-A('.59')*phi*10-A('.024')*100)
    assert high > 45
    assert 2*3684*6 > A('6.2')*10
    # Triangle bound on Re c3 dominated by its term linear in sigma.
    bound = (101270*5-4840*10-218*216-8*36*10-A('.014')*6*100-A('.00001')*1000)
    mix_sizes = [x*y for x in (6,10) for y in (phi**2,phi*10,100)]
    bound -= sum(A(str(a))*b for a,b in zip(mix_bounds,mix_sizes))
    assert bound > 407000 > 120
    return dict(trace_components_abs_max=10, second_coefficient_abs_max=45,
                cubic_abs_max=120, sigma_abs_strict_bounds=[5,6],
                phi_abs_strict_upper=.013, real_cubic_abs_strict_lower=407000)


def describe(x):
    return x.str(15)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bits',type=int,default=384)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    ctx.prec=args.bits
    m,minor=projected_matrices()
    c=coefficients(*m)
    tests=[(5,1,-2,3),(-6,-1,8,-9),(0,0,0,0)]
    for args_test in tests:
        check_formula(m,c,*args_test)
    m7,minor7=projected_matrices(7)
    assert not m7[0].det().contains(0)
    out=dict(n=8, bits=args.bits, pivot_rows=[2,4,6], pivot_minor=describe(minor),
             projected_det_T=describe(m[0].det()), exact_coverage=verify(c),
             n7_degree_check=dict(pivot_rows=[2,4,6], pivot_minor=describe(minor7),
                                  projected_det_T=describe(m7[0].det()),
                                  maximum_limiting_laurent_degree=5),
             direct_interpolation_fixtures=tests,
             coefficients={k: [describe(x) for x in v] if isinstance(v,list) else describe(v)
                           for k,v in c.items()})
    s=json.dumps(out,indent=2)+'\n'
    if args.output:
        args.output.write_text(s)
    else:
        print(s,end='')


if __name__=='__main__':
    main()
