"""Pure-imaginary swap pole audit from the Laurent series of the physical grid."""
import argparse
from itertools import product
import json
from math import comb, prod
from pathlib import Path

from flint import acb, acb_mat, arb as A, arb_mat as Mat, ctx, fmpq


def compressed_grid():
    n, side = 8, 9
    size = side**2
    theta = A.pi() / (n + 2)
    ground = [(A(2) / (n + 2)).sqrt() * ((i + 1)*theta).sin() for i in range(side)]
    psi = Mat(size, 1, [x*y for x in ground for y in ground])
    proj = psi * psi.transpose()
    op = Mat(size, size)
    for i in range(side):
        for j in range(side):
            h = i*side + j
            op[h,h] = 4*theta.cos()
            if i:
                op[h,h-side] = op[h-side,h] = -1
            if j:
                op[h,h-1] = op[h-1,h] = -1
    eye = Mat(size, size, [int(i == j) for i in range(size) for j in range(size)])
    reduced = (op + proj).inv() - proj
    assert all(e.contains(0) for e in (op*reduced - eye + proj).entries())
    # (op+sI)^(-1) = P/s + S - s S^2 + s^2 S^3 + O(s^3), s=2 delta.
    resolvent = {-1: proj, 0: reduced, 1: -reduced*reduced}
    resolvent[2] = -resolvent[1]*reduced
    u, v = {}, {}
    for power, r in resolvent.items():
        x = [r[h, n*side] for h in range(size)]
        u[power] = Mat(n,size,[x[h] if h//side == i else 0 for i in range(n) for h in range(size)])
        v[power] = Mat(size,n,[x[h] if h%side == j else 0 for h in range(size) for j in range(n)])
    transfer = {}
    for power in range(-3, 1):
        total = Mat(n,n)
        for i, j in product(resolvent, repeat=2):
            k = power - i - j
            if k in v:
                total += u[i] * resolvent[j] * v[k]
        transfer[power] = -2*total

    # The first pole has direction A. A column and a row of the second
    # give the two B directions modulo A. The three selected columns
    # are independently checked to have rank three.
    axes = [[transfer[-3][i,0],transfer[-2][i,0],transfer[-2][0,i]] for i in range(n)]
    pivot = (0,3,7)
    free = [i for i in range(n) if i not in pivot]
    block = Mat([axes[i] for i in pivot]).transpose()
    assert abs(block.det()) > 0
    top = block.solve(-Mat([axes[i] for i in free]).transpose())
    q = Mat(n,5,[top[pivot.index(i),j] if i in pivot else int(i == free[j])
                 for i in range(n) for j in range(5)])
    qt = q.transpose()
    for power in (-3,-2,-1):
        assert all(value.contains(0) for value in (qt * transfer[power] * q).entries())
    p = [sum(w*w for w in ground[i+1:]) for i in range(n)]
    left = Mat(n,n,[p[j] if j == i+1 else 0 for i in range(n) for j in range(n)])
    right = Mat(n,n,[1-p[i] if j == i+1 else 0 for i in range(n) for j in range(n)])
    common = Mat(n,n,[int(i == j) for i in range(n) for j in range(n)])
    field = Mat(n,n,[p[i] if i == j else 0 for i in range(n) for j in range(n)])
    return [qt*m*q for m in (transfer[0], common, field, left-left.transpose(), right-right.transpose())]


def interpolated_coefficients(matrices):
    t, common, field, left, right = matrices
    inv = t.inv()
    alpha, beta, eta_tr, mu_tr = [(inv * m).trace() for m in (left, right, field, common)]
    assert abs(beta) > 0 and abs(mu_tr) > 0 and abs(t.det()) > 0
    samples = [A(j)/8 for j in range(-5,6)]
    vandermonde = Mat([[r**j for j in range(11)] for r in samples]).inv()
    values = {}
    for arg in product(range(4), repeat=4):
        if sum(arg) > 3:
            continue
        sigma, ell, phi, m = arg
        im_l, eta = A(sigma) / 100000, A(phi) / 100000
        skew = im_l*left + ((ell - alpha*im_l)/beta)*right
        f = eta*field + ((m - eta_tr*eta)/mu_tr)*common
        observations = []
        for r in samples:
            real = t + r*skew - r*r*t.transpose()
            d = acb_mat(5,5,[acb(x,-r*y) for x,y in zip(real.entries(),f.entries())]).det()/t.det()
            observations.append([d.real,d.imag])
        co = vandermonde*Mat(observations)
        assert (co[1,0]-ell).contains(0) and (co[1,1]+m).contains(0)
        values[arg] = (co[2,0],co[2,1],co[3,0])

    # Multivariate Newton interpolation up to total degree three. The
    # exact determinant has that degree bound in the four controls for c3.
    binomials = [[1], [0,1], [0,fmpq(-1,2),fmpq(1,2)],
                 [0,fmpq(1,3),fmpq(-1,2),fmpq(1,6)]]
    coefficients = {k:[A(0)]*3 for k in values}
    for degree in values:
        sub = list(product(*(range(x+1) for x in degree)))
        difference = [A(0)]*3
        for b in sub:
            factor = (-1)**(sum(degree)-sum(b))*prod(comb(j,k) for j,k in zip(degree,b))
            difference = [p+factor*q for p,q in zip(difference,values[b])]
        for k in sub:
            weight = prod(binomials[d][j] for d,j in zip(degree,k))
            coefficients[k] = [p+weight*q for p,q in zip(coefficients[k],difference)]
    return coefficients, (alpha, beta, eta_tr, mu_tr)


def obstruction(co):
    # quad_re = Y + quadratic(sigma,ell) - quadratic(phi,m).
    y = co[0,0,0,0][0]
    a,b,c = [co[i,j,0,0][0] for i,j in ((2,0),(1,1),(0,2))]
    d,e,f = [-co[0,0,i,j][0] for i,j in ((2,0),(1,1),(0,2))]
    r,sm,h,k = [co[v][1] for v in ((1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1))]
    assert a > 0 and d > 0 and r > 0
    # If the ten compressed roots are unit, |ell|, |m| <= 10 and
    # |Re c2|, |Im c2| <= 45. Optimize the downward quadratic over all phi.
    def upper_before(s):
        return y+a*s*s+10*abs(b)*s+100*abs(c)+100*e**2/(4*d)+100*abs(f)
    assert upper_before(A("5.30")) < -45
    fmax = (10*abs(sm)+(45+100*abs(k))/A("5.30"))/(r-10*abs(h)/A("5.30"))
    assert fmax < A(".0126")
    smax = A("5.34")
    lower_after = y+a*smax**2-10*abs(b)*smax-100*abs(c)-d*fmax**2-10*abs(e)*fmax-100*abs(f)
    assert lower_after > 45 and 2*a*smax > 10*abs(b)
    # Real c3 has monomials of total degree one or three with even
    # total field degree. Bound every possible term except linear sigma.
    lead = (1,0,0,0)
    lower = abs(co[lead][2])*A("5.30")
    for powers, values in co.items():
        if powers != lead and sum(powers) in (1,3) and sum(powers[2:]) % 2 == 0:
            lower -= abs(values[2])*prod(x**j for x,j in zip((smax,10,fmax,10),powers))
    assert lower > 452000
    return {"required_abs_sigma_strict_interval":["5.30","5.34"],
            "required_abs_phi_upper":fmax.str(16),
            "lower_abs_Re_c3":lower.str(16), "all_unit_necessary_bound":120}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits",type=int,default=384)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    ctx.prec=args.bits
    matrices=compressed_grid()
    co,traces=interpolated_coefficients(matrices)
    out={"n":8, "precision_bits":args.bits, "resolvent_dimension":81,
         "nullspace_pivot_rows":[0,3,7], "projected_T_determinant":matrices[0].det().str(16),
         "left_right_skew_eta_mu_traces":[v.str(16) for v in traces],
         "direct_tensor_interpolation":{"r_nodes":11,"four_control_nodes":35},
         "necessary_condition_conflict":obstruction(co)}
    encoded=json.dumps(out,indent=2)+"\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded,end="")
