"""Certify a seven-bit parameter box by Schur complements and a Bloch root count.

The only floating-point operations are guesses for the centers of ten disjoint
momentum arcs. All root counts, pair separations and inequalities use Arb.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
import json
from math import atan2, ceil, tan
from pathlib import Path
import sys

import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpq

CONTRIB = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CONTRIB / "d7_campaign_20261129"))
from seven_bit_transfer import clock_weight_bounds, hopping_matrix
sys.path.insert(0, str(CONTRIB / "d7_larger_n_20261129" / "audit"))
from physical import clock_controls


def scalar(v):
    v = F(v)
    return arb(fmpq(v.numerator, v.denominator))


def rangemat(rows):
    return acb_mat([[scalar(x) for x in row] for row in rows])


def norm(a):
    """Frobenius upper bound on the spectral norm."""
    return sum(abs(x)**2 for x in a.entries()).sqrt().upper()


def star(a):
    return a.conjugate().transpose()


def center_data(data):
    n = data["n"]
    if n != 7:
        raise ValueError("requires seven bits")
    a = F(data["mass"])
    weights = [scalar(lo).union(scalar(hi)) for lo, hi in clock_weight_bounds(ctx.prec)]
    assert a > 0 and scalar(a**2) > 4-18*weights[0]
    assert sum(weights).contains(1)
    left, ll, rr = clock_controls(weights)
    assert all((v-sum(weights[i+1:])).contains(0) for i, v in enumerate(left))
    assert all((v-sum(weights[i+2:])).contains(0) for i, v in enumerate(ll))
    assert all((v-sum(weights[:i+1])).contains(0) for i, v in enumerate(rr))
    # Independent literal L1,R1 and LL/RR real/imaginary generators.
    bg = [acb_mat(n, n) for _ in range(6)]
    for i, probability in enumerate(left):
        bg[0][i,i], bg[1][i,i] = probability, 1-probability
    for i, (x, y) in enumerate(zip(ll, rr)):
        for which, b in enumerate((x, acb(0,x), y, acb(0,y)), 2):
            bg[which][i,i+1] = b
            bg[which][i+1,i] = acb(b).conjugate()
    mu, eta = (F(data[key]) for key in ("mu", "eta"))
    controls = [mu+eta, mu, *map(F, data["kappaL"]), *map(F, data["kappaR"])]
    center = acb_mat(n,n)
    for b, c in zip(bg, controls):
        center += scalar(c)*b
    t = rangemat(hopping_matrix(n, a))
    return center, bg, t, weights[0]


def symbol_data(data, radius):
    n, a = data["n"], F(data["mass"])
    if radius <= 0:
        raise ValueError("requires a positive mass radius")
    center, bg, t, w0 = center_data(data)
    assert a-2*radius > 0 and scalar((a-2*radius)**2) > 4-18*w0
    sides = [-2, -1, 1, 2]
    side = [hopping_matrix(n, a+k*radius) for k in sides]
    upper = [[(y-x)/radius for x,y in zip(row1,row2)]
             for row1,row2 in zip(side[0],side[1])]
    lower = [[(y-x)/radius for x,y in zip(row1,row2)]
             for row1,row2 in zip(side[2],side[3])]
    assert all(u >= l >= 0 for high, low in zip(upper,lower) for u,l in zip(high,low))
    d = rangemat([[(u+l)/2 for u,l in zip(high,low)] for high,low in zip(upper,lower)])
    remainder = norm(rangemat([[(u-l)/2 for u,l in zip(high,low)]
                               for high,low in zip(upper,lower)]))
    return center, bg, t, d, remainder


def roots_of_unity(size):
    roots = []
    for k in range(size):
        angle = 2*arb.pi()*k/size
        roots.append(acb(angle.cos(), angle.sin()))
    return roots


def fourier(values, phases):
    size = len(values)
    return [sum(val*phases[(-j*k)%size] for k,val in enumerate(values))/size
            for j in range(size)]


def arc_guesses(m,t,phases):
    samples = [z**7*(m+z*t+z.conjugate()*t.transpose()).det() for z in phases]
    coeffs = fourier(samples, phases)
    roots = np.roots([complex(c) for c in coeffs[::-1]])
    candidates = sorted(atan2(z.imag,z.real) for z in roots if abs(abs(z)-1)<.005)
    if len(candidates) != 10:
        raise ArithmeticError("numerical arc guesses failed")
    return [F(round(tan(k/2)*10**8),10**8) for k in candidates]


def phase(q):
    return acb(scalar((1-q*q)/(1+q*q)), scalar(2*q/(1+q*q)))


def determinant_cover(m,t,d,remainder,bg,da,e,phases,r):
    """Two zeros of P(z)=det(T^t+zM+z^2T) in |z|<r, for the full box."""
    weak = sum(norm(b) for b in bg)
    inv_t = t.inv()
    nondegeneracy = (norm(inv_t*d)+norm(inv_t)*remainder)*da
    assert nondegeneracy < 1, "degree-14 Bloch polynomial unresolved"
    dets, errors = [], []
    for point in phases:
        z = r*point
        u = t.transpose()+z*m+z**2*t
        inv = u.inv()
        det = u.det()
        # Keep the mass displacement common to all matrix entries.
        relative = (norm(inv*(d.transpose()+z**2*d))*da
                    + norm(inv)*((1+r*r)*remainder*da+r*weak*e)).upper()
        dets.append(det)
        errors.append((abs(det)*((1+relative)**7-1)).upper())
    coeffs = fourier(dets, phases)
    # 15 distinct samples on this circle recover 15 scaled coefficients
    # r^j P_j exactly. Each Fourier error is bounded by the sample mean.
    total_error = sum(errors)
    main = abs(coeffs[2]).lower()
    others = sum(abs(v).upper() for j,v in enumerate(coeffs) if j != 2)
    assert main > others+total_error, "Rouche inequality unresolved"
    return dict(bloch_disk_radius=r.str(8), inside_roots_counted_with_multiplicity=2,
                transfer_inverse_perturbation_upper=nondegeneracy.str(12),
                nominal_quadratic_dominance_ratio=(main/others).str(12),
                full_box_fraction_of_quadratic_spent=((others+total_error)/main).str(12))


def principal(a, indices):
    return acb_mat([[a[i,j] for j in indices] for i in indices])


def schur_endpoint(z,m,t,d,remainder,bg,da,e):
    """Inertia sign at the given endpoint, uniformly in the requested box."""
    h = m+z*t+z.conjugate()*t.transpose()
    d0 = z*d+z.conjugate()*d.transpose()
    dh = ((norm(d0)+2*remainder)*da + sum(norm(b) for b in bg)*e).upper()
    # Select a well-conditioned principal block. Only the verification uses
    # its inverse, so its exact choice is immaterial.
    v,c,gap = schur_vector(h)
    assert gap > dh
    vstar = star(v)
    nominal = (vstar*h*v)[0,0]
    assert nominal.imag.contains(0)
    vnorm = norm(v)
    linear_mass = (abs((vstar*d0*v)[0,0]) + 2*remainder*vnorm**2).upper()
    linear_weak = sum(abs((vstar*b*v)[0,0]).upper() for b in bg)
    rv = ((norm(d0*v)+2*remainder*vnorm)*da + sum(norm(b*v) for b in bg)*e).upper()
    correction = (linear_mass*da + linear_weak*e + rv**2/(gap-dh)).upper()
    absolute = abs(nominal.real).lower()
    assert absolute > correction, f"Schur sign unresolved; fraction {correction/absolute}"
    cdet = c.det()
    assert cdet.imag.contains(0)
    product = cdet.real*nominal.real
    assert product > 0 or product < 0
    squared_lower = sum(abs(x)**2 for x in v.entries()).lower()
    return (1 if product > 0 else -1), (correction/absolute).upper(), (linear_mass/squared_lower).upper()


def schur_vector(h):
    """Complete the square in h with one fixed physical orbital component."""
    n = h.nrows()
    options = []
    for i in range(n):
        indices = [j for j in range(n) if j!=i]
        c = principal(h, indices)
        inv = c.inv()
        gap = 1/norm(inv)
        options.append((float(gap), i, indices, c, inv, gap))
    _, i, indices, c, inv, gap = max(options,key=lambda a: a[0])
    v = acb_mat(n,1)
    v[i,0] = 1
    tail = -(inv*acb_mat([[h[j,i]] for j in indices]))
    for index,j in enumerate(indices):
        v[j,0] = tail[index,0]
    return v,c,gap


def choose_shifts(zs,m,t,d,err,bg,da,e):
    """Round linear-response arc guesses up to a grid; endpoint tests prove them."""
    shifts = []
    for z in zs:
        v,_,_ = schur_vector(m+z*t+z.conjugate()*t.transpose())
        vstar = star(v)
        slope = abs((vstar*(acb(0,1)*(z*t-z.conjugate()*t.transpose()))*v)[0,0])
        mass = abs((vstar*(z*d+z.conjugate()*d.transpose())*v)[0,0])+2*err*norm(v)**2
        weak = sum(abs((vstar*b*v)[0,0]) for b in bg)
        estimated = float((mass*da+weak*e)/slope)
        shifts.append(F(max(1,ceil(112000*estimated)),200000))
    return shifts


def certify_box(data, mass_radius, weak_radius, shifts, weak_axes, literal_centers=None):
    m,bg,t,d,err = symbol_data(data,mass_radius)
    if weak_axes == "mu_eta":
        # mu multiplies the identity, eta the L1 probability.
        bg = [bg[0]+bg[1], bg[0], *bg[2:]]
    da,e = scalar(mass_radius),scalar(weak_radius)
    roots = roots_of_unity(15)
    cover = determinant_cover(m,t,d,err,bg,da,e,roots,scalar(F(1,1000)))
    centers = arc_guesses(m,t,roots) if literal_centers is None else literal_centers
    zs = [phase(q) for q in centers]
    if shifts is None:
        shifts = choose_shifts(zs,m,t,d,err,bg,da,e)
    if len(shifts)==1:
        shifts=shifts*len(centers)
    if len(shifts)!=len(centers) or min(shifts)<=0:
        raise ValueError("supply one positive Cayley rotation per center")
    # Radius bounds 2 sin(arctan(s)) < 2s cover the full arcs.
    radii = [scalar(2*s) for s in shifts]
    minimum = min((abs(x-y)-u-v).lower()
                  for (x,u),(y,v) in combinations(zip(zs,radii),2))
    assert minimum > 0
    pairs = [(x*y,u+v) for (x,u),(y,v) in combinations_with_replacement(zip(zs,radii),2)]
    product_gap = min((abs(x-y)-u-v).lower() for (x,u),(y,v) in combinations(pairs,2))
    assert len(pairs)==55 and product_gap>0, "pair-product guard arcs overlap"
    spent, deriv = [], []
    for z,shift in zip(zs,shifts):
        signs = []
        for s in (-shift,shift):
            sign, fraction, mass_response = schur_endpoint(z*phase(s),m,t,d,err,bg,da,e)
            signs.append(sign)
            spent.append(fraction)
            deriv.append(mass_response)
        assert signs[0]*signs[1] == -1
    return dict(input=data, working_precision_bits=ctx.prec, weak_coordinate_system=weak_axes,
                mass_halfwidth=str(mass_radius), six_independent_weak_halfwidths=str(weak_radius),
                tangent_half_arcwidths=[str(s) for s in shifts],
                arc_center_cayley_rationals=[str(q) for q in centers],
                root_count_over_full_box=10, unordered_products_including_doubles=55,
                distinct_pair_product_comparisons=1485, signed_endpoints=20,
                minimum_root_chord_lower=minimum.str(14),
                minimum_pair_product_chord_lower=product_gap.str(14),
                largest_Schur_guard_fraction_spent=max(spent).str(14),
                largest_guard_mass_Rayleigh_derivative_upper=max(deriv).str(14),
                complex_plane_count=cover)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--mass-radius",type=F,required=True)
    p.add_argument("--weak-radius",type=F,required=True)
    p.add_argument("--shift",type=F,nargs="+",
                   help="tan(half angular radius), one value or ten; default uses linear response guesses")
    p.add_argument("--axes",choices=["physical_fields","mu_eta"],default="mu_eta")
    p.add_argument("--output",type=Path)
    args = p.parse_args()
    ctx.prec = 384
    result = certify_box(json.loads(args.input.read_text()), args.mass_radius,
                         args.weak_radius,args.shift,args.axes)
    s = json.dumps(result,indent=2)+"\n"
    if args.output:
        args.output.write_text(s)
    else:
        print(s,end="")


if __name__ == "__main__":
    main()
