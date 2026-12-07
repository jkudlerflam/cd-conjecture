"""Interval Newton test of the six reciprocal node constraints at n=7.

Variables are the mass and the five physical real weak controls. The Jacobian
uses the adjugate of the physical Bloch matrix. This stays defined on a
parameter box containing an exact Fermi zero.
"""

import argparse
import json
from pathlib import Path
import sys

from flint import acb, acb_mat, arb, arb_mat, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE / "audit"))
from harmonic_box import clock_generators, scalar
from certify_point import upper_decimal
from certify import lower_decimal


def identity(n, matrix):
    return matrix(n, n, [int(i == j) for i in range(n) for j in range(n)])


def physical_transfer(n, mass):
    s = n + 1
    dim = s*s
    grid = arb_mat(dim,dim,[
        2*mass if i == j else -int(abs(i//s-j//s) + abs(i%s-j%s) == 1)
        for i in range(dim) for j in range(dim)])
    inv = grid.inv()
    source = arb_mat(dim,1,[inv[i,n*s] for i in range(dim)])
    derivative_source = -2*inv*source
    def selected(vec, axis):
        return arb_mat(dim,n,[vec[i,0] if (i//s if axis == 0 else i%s) == j else 0
                             for i in range(dim) for j in range(n)])
    left, right = selected(source,0), selected(source,1)
    rl, rr = inv*left, inv*right
    t = -2*left.transpose()*rr
    dt = -2*(selected(derivative_source,0).transpose()*rr - 2*rl.transpose()*rr
             + rl.transpose()*selected(derivative_source,1))
    return t, dt


def adjugate(h):
    n = h.nrows()
    coefficients = h.charpoly()
    eye = identity(n,acb_mat)
    adj = eye
    for j in range(n-1,0,-1):
        adj = adj*h + coefficients[j]*eye
    return (-1)**(n-1)*adj


def equations(parameters):
    n = 7
    mass,*weak = parameters
    t,dt = physical_transfer(n,mass)
    basis = clock_generators(n)[:5]
    m = arb_mat(n,n)
    for value,g in zip(weak,basis):
        m += value*g
    inverse_trace = (t.inv()*m).trace()
    t, dt, m = acb_mat(t), acb_mat(dt), acb_mat(m)
    f, jac = [], []
    for j in range(6):
        phase = (acb(0,arb.pi()*(2*j+1)/12)).exp()
        h = m + phase*t + phase.conjugate()*t.transpose()
        derivative = phase*dt + phase.conjugate()*dt.transpose()
        adj = adjugate(h)
        f.append(h.det().real)
        jac.append([(adj*g).trace().real for g in [derivative,*map(acb_mat,basis)]])
    return arb_mat(6,1,f),arb_mat(jac),inverse_trace


def sup_norm(matrix):
    return max(sum(abs(matrix[i,j]).upper() for j in range(matrix.ncols()))
               for i in range(matrix.nrows()))


def verify(path,radius):
    point = json.loads(path.read_text())
    assert point["n"] == 7 and all(scalar(point[k][1]).is_zero() for k in ("kappaL","kappaR"))
    center = list(map(scalar,[point["mass"],point["mu"],point["eta"],point["kappaL"][0],
                             point["kappaR"][0],point["zeta"]]))
    r = scalar(radius)
    displacement = (-r).union(r)
    f, j0, _ = equations(center)
    _, jbox, trace_box = equations([x + displacement for x in center])
    c = j0.mid().inv().mid()
    assert abs(c.det()) > 0
    contraction = sup_norm(identity(6,arb_mat) - c*jbox)
    residual = sup_norm(c*f)
    assert contraction < 1 and residual + contraction*r < r
    last_cosine = -trace_box/2
    assert last_cosine > 1
    return dict(source=path.name, bits=ctx.prec, physical_coordinate_order=["a","mu","eta","Re kL","Re kR","zeta"],
                independent_halfwidth=radius, nodes="cos((2j+1)pi/12), 0<=j<6",
                preconditioned_residual_upper=upper_decimal(residual),
                contraction_infinity_norm_upper=upper_decimal(contraction),
                unique_real_solution_in_box=True, full_rank_jacobian_throughout_box=True,
                seventh_cosine_at_solution=last_cosine.str(30),
                seventh_cosine_lower=lower_decimal(last_cosine.lower()))


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--radius",default="1e-37")
    p.add_argument("--bits",type=int,default=768)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    ctx.prec=a.bits
    out=verify(a.input,a.radius)
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(out)
