"""Independent derivative and interval Newton audit for six prescribed cosines.

Build the square-grid Green function and its mass derivative in the tensor
product of its two sine eigenbases. Differentiate the determinant by column
multilinearity, including at singular Fermi matrices.
"""
import json
from hashlib import sha256
from pathlib import Path
import sys

from flint import acb, acb_mat, arb, arb_mat, ctx

from harmonic_box import CONTRIB, HERE, PRIOR, scalar
from certify import lower_decimal, real_value
from certify_point import upper_decimal

sys.path.insert(0,str(HERE.parent))
import local_nodes


def transfer(mass):
    n, s = 7, 8
    angle = arb.pi()/(s+1)
    sine = [[(2*arb(1)/(s+1)).sqrt()*((i+1)*(p+1)*angle).sin() for p in range(s)]
            for i in range(s)]
    eigen = [2*((p+1)*angle).cos() for p in range(s)]
    dim = s*s
    basis = arb_mat(dim,dim,[sine[i//s][j//s]*sine[i%s][j%s]
                             for i in range(dim) for j in range(dim)])
    weights = [1/(2*mass-eigen[p]-eigen[q]) for p in range(s) for q in range(s)]
    def spectral(coeff):
        return arb_mat(dim,dim,[basis[i,j]*coeff[j] for i in range(dim) for j in range(dim)])*basis.transpose()
    resolvent = spectral(weights)
    dresolvent = spectral([-2*w*w for w in weights])
    def restrict(r, axis):
        return arb_mat(dim,n,[r[i,n*s] if (i//s,i%s)[axis] == j else 0
                              for i in range(dim) for j in range(n)])
    left,right = restrict(resolvent,0), restrict(resolvent,1)
    dleft,dright = restrict(dresolvent,0), restrict(dresolvent,1)
    return (-2*left.transpose()*resolvent*right,
            -2*(dleft.transpose()*resolvent*right + left.transpose()*dresolvent*right +
                left.transpose()*resolvent*dright))


def physical_fields():
    n = 7
    w = [2*((j+1)*arb.pi()/9).sin()**2/9 for j in range(n+1)]
    fields = [arb_mat(n,n) for _ in range(5)]
    number, left, ll, rr, wr1 = fields
    for i in range(n):
        number[i,i], left[i,i], wr1[i,i] = 1, sum(w[i+1:]), w[i]
        if i+1 < n:
            ll[i,i+1] = ll[i+1,i] = sum(w[i+2:])
            rr[i,i+1] = rr[i+1,i] = sum(w[:i+1])
    return fields


def fit(parameters):
    n = 7
    t,dt = transfer(parameters[0])
    fields = physical_fields()
    onsite = sum((v*g for v,g in zip(parameters[1:],fields)), arb_mat(n,n))
    trace = (t.inv()*onsite).trace()
    mt = acb_mat(t)
    ds = acb_mat(dt)
    def derivative(matrix, delta):
        # det is multilinear in its columns, so its directional derivative
        # is the sum over replacing one original column by the direction.
        value = acb(0)
        for j in range(n):
            rep = acb_mat(matrix)
            for i in range(n):
                rep[i,j] = delta[i,j]
            value += rep.det()
        return real_value(value)
    f,jac = [],[]
    for j in range(6):
        theta = (2*j+1)*arb.pi()/12
        z=acb(theta.cos(),theta.sin())
        h=acb_mat(onsite)+z*mt+z.conjugate()*mt.transpose()
        dh=z*ds + z.conjugate()*ds.transpose()
        f.append(real_value(h.det()))
        jac.append([derivative(h,d) for d in (dh,*map(acb_mat,fields))])
    return arb_mat(6,1,f),arb_mat(jac),trace


def sup(m):
    return max(sum(abs(m[i,j]).upper() for j in range(m.ncols())) for i in range(m.nrows()))


def main():
    ctx.prec=768
    path=HERE.parent/"continuation/seven_reciprocal.json"
    point=json.loads(path.read_text())
    order=("mass","mu","eta","Re kappaL","Re kappaR","zeta")
    center=[scalar(x) for x in (point["mass"],point["mu"],point["eta"],point["kappaL"][0],
                                point["kappaR"][0],point["zeta"])]
    f,j,trace=fit(center)
    f2,j2,trace2=local_nodes.equations(center)
    assert f.overlaps(f2) and j.overlaps(j2) and trace.overlaps(trace2)
    assert abs(j.det()) > 0
    c=j.mid().inv().mid()
    assert abs(c.det()) > 0
    res=sup(c*f)
    identity=arb_mat(6,6,[int(i==k) for i in range(6) for k in range(6)])
    tests=[]
    for radius in ("1e-22","1e-37"):
        r=scalar(radius)
        d=(-r).union(r)
        _,jj,tr=fit([x+d for x in center])
        _,official,_=local_nodes.equations([x+d for x in center])
        # The common exact Jacobian lies in both interval boxes. Require overlap
        # for all entries and certify the sup norm with the tighter intersections.
        tight=arb_mat(6,6,[jj[i,k].intersection(official[i,k]) for i in range(6) for k in range(6)])
        candidate=sup(identity-c*jj)
        bound=sup(identity-c*tight)
        assert candidate < 1 and res+candidate*r < r
        assert bound < 1 and res+bound*r < r and -tr/2 > 1
        tests.append({"radius":radius, "all_36_interval_derivative_enclosures_overlap":True,
                      "independent_whole_box_contraction_upper":upper_decimal(candidate),
                      "intersection_contraction_upper":upper_decimal(bound),
                      "center_correction_upper":upper_decimal(res),
                      "seventh_cosine_at_the_unique_solution":(-tr/2).str(30),
                      "seventh_cosine_lower":lower_decimal((-tr/2).lower())})
    out={"scope":"Six fixed reciprocal T6 nodes; n=7 and five real WR1 controls plus carrier mass.",
         "precision_bits":ctx.prec, "coordinate_order":list(order),
         "derivative_method":"tensor sine resolvent and its diagonal derivative; column determinant insertions",
         "all_36_center_jacobian_entries_overlap":True, "all_six_node_determinants_overlap":True,
         "source_sha256":{str(p.relative_to(CONTRIB)):sha256(p.read_bytes()).hexdigest() for p in
             [path, Path(__file__).resolve(), HERE.parent/"local_nodes.py", HERE/"physical_wr1.py",
              HERE/"harmonic_box.py", HERE/"certify_point.py", PRIOR/"certify.py"]},"boxes":tests}
    print(json.dumps(out,indent=2))


if __name__ == "__main__":
    main()
