"""Original seven-state point audit by square-grid recurrence and physical eigenvectors."""
import argparse
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import sys

from flint import acb, acb_mat, arb, ctx

from stability import (CONTRIB, arc_guesses, center_data, determinant_cover, hopping_matrix,
                       phase, principal, roots_of_unity, scalar, schur_vector, star)
from physical import carrier_hopping
sys.path.insert(0,str(CONTRIB/"unbounded_smaller_d_20261128"/"compression_rules"))
from bond7_chiral import LETTERS, directed_rules


def interval_phase(q):
    return acb(1-q*q,2*q)/(1+q*q)


def sign(x):
    assert x.imag.contains(0)
    if x.real>0:
        return 1
    if x.real<0:
        return -1
    raise ArithmeticError("unresolved Hermitian determinant")


def root_interval(m,t,z):
    """Isolate a sign change in z exp(2i atan(u)); the global count excludes extras."""
    def f(u):
        w = z*phase(u)
        return sign((m+w*t+w.conjugate()*t.transpose()).det())
    l,h = -F(1,10**6), F(1,10**6)
    left = f(l)
    assert left*f(h)==-1
    while h-l>F(1,2**110):
        mid=(l+h)/2
        if f(mid)==left:
            l=mid
        else:
            h=mid
    return z*interval_phase(scalar(l).union(scalar(h)))


def selector_cost(d, w0, g, lam):
    nu = scalar(F(5,3))
    vacuum_max = (4-18*w0).sqrt()
    delta = scalar(d["mass"])-vacuum_max
    tau = (scalar(g)*scalar(lam)*w0)**2
    assert delta>scalar(g)
    l,r = (acb(*map(scalar,d[k])) for k in ("kappaL","kappaR"))
    mu, eta = (scalar(d[k]) for k in ("mu","eta"))
    weak_fields = [mu+eta,mu]
    eps = tau*(max(abs(x).upper() for x in weak_fields)
               +max(abs(x).upper() for x in (l,r)))
    density=(nu-vacuum_max)/8
    f7,f9=(nu-2*(arb.pi()/(b+1)).cos()-b*density for b in (7,9))
    sigma = min(v.lower() for v in (f7,f9,-density))
    gamma = min(v.lower() for v in (f7/7,f9/9,-density))
    margin = sigma*(1-eps/gamma)-2*arb(2).sqrt()*scalar(lam)
    assert margin>0 and gamma>eps
    coeffs = []
    directed = set()
    for out,inn,val in directed_rules(g,lam,1,1):
        if inn==("L0","L1"):
            val=tau*l
        elif inn==("R0","R1"):
            val=tau*r
        else:
            val=scalar(val)
        z=acb(val)
        if not z.is_zero():
            coeffs.append(z)
            assert (out,inn) not in directed and (inn,out) not in directed
            directed.update(((out,inn),(inn,out)))
    physical=[arb(0),tau*(mu+eta),arb(0),tau*mu,nu,nu+delta,nu+delta]
    assert LETTERS==("L0","L1","R0","R1","W","A","B")
    on=[v for v in physical if not v.is_zero()]
    split=[(v+u)/2 for v in physical for u in physical if not (v+u).is_zero()]
    assert all(abs(v)>0 for v in split)
    comp=[abs(v) for z in coeffs for v in (z.real,z.imag) if not v.is_zero()]
    weak_comp=[abs(x) for x in (*weak_fields,l.real,l.imag,r.real,r.imag) if not x.is_zero()]
    weak_amp=[abs(x) for x in (*weak_fields,l,r) if not x.is_zero()]

    def spread(v):
        # All actual coefficients lie in the balls; select min/max via both
        # outward endpoints so close entries also have a sound enclosure.
        lo=max(x.lower() for x in v)/min(x.upper() for x in v)
        hi=max(x.upper() for x in v)/min(x.lower() for x in v)
        return lo.union(hi).str(14)

    counts={}
    for name,diag in (("on_site_projector_and_directed_transition_basis",on),
                      ("symmetric_split_bond_matrix_units",split)):
        counts[name]=dict(nonzero_diagonal=len(diag),directed_offdiagonal=len(directed),
                          hermitian_transition_supports=len(coeffs),offdiagonal_real_generators=len(comp),
                          real_terms=len(comp)+len(diag),matrix_units=len(diag)+len(directed),
                          full_real_spread=spread(comp+list(map(abs,diag))),
                          full_complex_magnitude_spread=spread([abs(v) for v in coeffs+diag]))
    return dict(nu="5/3",g=str(g),lambda_port=str(lam),K=0,delta=delta.str(15),
                tau=tau.str(15),epsilon=eps.str(15),sigma_lower=sigma.str(15),
                gamma_lower=gamma.str(15),wrong_cell_margin_lower=margin.lower().str(15),
                weak_quadrature_spread=spread(weak_comp),weak_complex_magnitude_spread=spread(weak_amp),
                bases=counts)


def check(d):
    n,a=d["n"],F(d["mass"])
    m,bg,t,w0=center_data(d)
    exact = hopping_matrix(n,a)
    assert carrier_hopping(n,a)==exact, "row recurrence disagrees with companion moment transfer"
    nodes = roots_of_unity(15)
    zero = acb_mat(7,7)
    count=determinant_cover(m,t,zero,arb(0),bg,arb(0),arb(0),nodes,scalar(F(1,1000)))
    guesses = arc_guesses(m,t,nodes)
    zs = [root_interval(m,t,phase(q)) for q in guesses]
    slopes, inertia = [], []
    for z in zs:
        h=m+z*t+z.conjugate()*t.transpose()
        v,c,_=schur_vector(h)
        assert all(x.contains(0) for x in (h*v).entries())
        deriv=acb(0,1)*(z*t-z.conjugate()*t.transpose())
        vel=(star(v)*deriv*v)[0,0]/sum(abs(x)**2 for x in v.entries())
        assert vel.imag.contains(0) and (vel.real>0 or vel.real<0)
        slopes.append(vel.real)
        signs=[1]+[sign(principal(c,list(range(k))).det()) for k in range(1,7)]
        negative=sum(x!=y for x,y in zip(signs,signs[1:]))
        inertia.append([negative,1,n-1-negative])
    positive=sum(v>0 for v in slopes)
    negative=sum(v<0 for v in slopes)
    assert positive==negative==5
    minimum=min(abs(x-y).lower() for x,y in combinations(zs,2))
    products=[x*y for x,y in combinations_with_replacement(zs,2)]
    gap=min(abs(x-y).lower() for x,y in combinations(products,2))
    assert minimum>0 and gap>0
    counts=[selector_cost(d,w0,g,lam) for g,lam in
            [(F(1,10**6),F(1,10**6)),(F(1,200),F(1,1000))]]
    return dict(input=d,working_precision_bits=ctx.prec,
                equal_exact_grid_recurrence_and_companion_T_entries=n*n,
                root_count=len(zs),positive_slope_count=positive,negative_slope_count=negative,
                products_including_doubles=len(products),product_comparisons=1485,
                min_root_chord_lower=minimum.str(14),pair_product_chord_lower=gap.str(14),
                minimum_absolute_Hellmann_Feynman_speed_lower=min(abs(x).lower() for x in slopes).str(14),
                signed_orthonormal_cell_velocities=[x.str(16) for x in slopes],
                inertia_negative_zero_positive=inertia,bloch_disk=count,
                selector_witnesses=counts)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    ctx.prec=384
    result=json.dumps(check(json.loads(args.input.read_text())),indent=2)+"\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result,end="")
