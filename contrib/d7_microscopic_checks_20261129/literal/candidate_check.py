"""Compare an n=4 candidate against exact scalar and measured physical input.

The determinant and true band velocity intervals use only rational/integer
operations. NumPy proposes brackets and the separate float64 band readout.
"""
import argparse
from fractions import Fraction as F
from functools import reduce
import hashlib
from itertools import combinations, combinations_with_replacement, permutations
import json
import math
from pathlib import Path

import numpy as np

from bond_projection import band_diagnostics


def cmul(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def csum(*xs):
    return sum(a for a,_ in xs), sum(b for _,b in xs)


def conj(z):
    return z[0], -z[1]


def scale(z, amount):
    return amount*z[0], amount*z[1]


def unpack(raw):
    return [[(F(real), F(imag)) for real,imag in zip(x,y)] for x,y in zip(raw["real"],raw["imag"])]


def read_candidate(path):
    data = json.loads(path.read_text())
    if "physical_controls" in data:
        return data
    return dict(n=data["n"], carrier_mass=data["mass"], physical_controls=dict(
        mu=data["mu"],eta=data["eta"],Re_kappaL=data["kappaL"][0],Im_kappaL=data["kappaL"][1],
        Re_kappaR=data["kappaR"][0],Im_kappaR=data["kappaR"][1]))


def assemble(controls, profiles, t, shift):
    n = len(t)
    mu, eta = F(controls["mu"]), F(controls["eta"])
    left = F(controls["Re_kappaL"]), F(controls["Im_kappaL"])
    right = F(controls["Re_kappaR"]), F(controls["Im_kappaR"])
    p, ell, r = profiles
    onsite = [[scale(csum(shift[i][j],conj(shift[j][i])), F(1,2)) for j in range(n)] for i in range(n)]
    for i, value in enumerate(p):
        onsite[i][i] = csum(onsite[i][i], (mu+eta*value, 0))
    for i, (xi, yi) in enumerate(zip(ell,r)):
        value = csum(scale(left,xi),scale(right,yi))
        onsite[i][i+1] = csum(onsite[i][i+1],value)
        onsite[i+1][i] = csum(onsite[i+1][i],conj(value))
    return onsite, t


def polynomial_matrix(onsite,t):
    n = len(onsite)
    coefficients = []
    for i in range(n):
        row = []
        for j in range(n):
            m, a, b = onsite[i][j], t[i][j], conj(t[j][i])
            sym, antisym = csum(a,b), csum(a,scale(b,-1))
            row.append([csum(m,sym),cmul((0,2),antisym),csum(m,scale(sym,-1))])
        coefficients.append(row)
    denominator = math.lcm(*(x.denominator for row in coefficients for entry in row
                             for coefficient in entry for x in coefficient))
    integers = [[[(int(a*denominator),int(b*denominator)) for a,b in entry]
                 for entry in row] for row in coefficients]
    return integers, denominator


def multiply_polys(p,q):
    result = [(0,0)]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i+j] = csum(result[i+j],cmul(a,b))
    return result


def determinant(matrix, indices):
    result = [(0,0)]*(2*len(indices)+1)
    for perm in permutations(indices):
        inversions = sum(a>b for a,b in combinations(perm,2))
        term = [((-1)**inversions,0)]
        for row,column in zip(indices,perm):
            term = multiply_polys(term,matrix[row][column])
        result = [csum(x,y) for x,y in zip(result,term)]
    assert all(b==0 for _,b in result)
    return [a for a,_ in result]


def pp_sign(p,t):
    # Homogeneous integer Horner evaluation at N/D, dropping positive D^degree.
    total = p[-1]
    den_power = 1
    for coefficient in reversed(p[:-1]):
        den_power *= t.denominator
        total = total*t.numerator + coefficient*den_power
    return (total>0)-(total<0)


def pmul(x,y):
    products = [a*b for a in x for b in y]
    return min(products),max(products)


def interval_value(coefficients, interval):
    bounds = (F(0),F(0))
    for value in reversed(coefficients):
        lower,upper = pmul(bounds,interval)
        bounds = lower+value, upper+value
    return bounds


def refine(p, approximate):
    center = F(round(approximate*10**8),10**8)
    radius = F(1,10**6)
    a,b = center-radius,center+radius
    sa,sb = pp_sign(p,a), pp_sign(p,b)
    if sa*sb != -1:
        raise ValueError(f"Unbracketed proposal at {float(center)}")
    coarse = [str(a),str(b)]
    for _ in range(85):
        mid = (a+b)/2
        sm = pp_sign(p,mid)
        if sm == sa:
            a = mid
        elif sm == sb:
            b = mid
        else:
            return coarse,(mid,mid)
    return coarse,(a,b)


def chord_lower_bound(intervals):
    def circle(z):
        return (1-z*z)/(1+z*z), 2*z/(1+z*z)
    centers = [circle((a+b)/2) for a,b in intervals]
    # |z(t)-z(mid)| <= 2 |t-mid|. Product errors add for unit factors.
    radii = [b-a for a,b in intervals]
    products = [(cmul(centers[i],centers[j]), radii[i]+radii[j])
                for i,j in combinations_with_replacement(range(len(centers)),2)]
    bound = F(2)
    decimal_scale = 10**18
    for (x,r),(y,s) in combinations(products,2):
        squared = (x[0]-y[0])**2 + (x[1]-y[1])**2
        floor = math.isqrt((squared.numerator*decimal_scale**2)//squared.denominator)
        bound = min(bound,F(floor,decimal_scale)-r-s)
    return bound


def as_array(a):
    return np.array([[complex(*x) for x in row] for row in a])


def resolve(onsite,t):
    h, denominator = polynomial_matrix(onsite,t)
    n = len(h)
    whole = determinant(h,range(n))
    sub = [sum(values) for values in zip(*(determinant(h,ind) for ind in combinations(range(n),n-1)))]
    derivative = [j*v for j,v in enumerate(whole)][1:]
    gcd = reduce(math.gcd,whole)
    primitive = [i//gcd for i in whole]
    normalized = np.array([float(F(i,max(abs(x) for x in primitive))) for i in primitive])
    proposals = np.roots(normalized[::-1])
    assert len(proposals)==2*n and np.max(np.abs(proposals.imag))<1e-8
    checks = [refine(whole,float(r)) for r in sorted(proposals.real)]
    intervals = [v for _,v in checks]
    assert all(b<c for (_,b),(c,_) in zip(intervals,intervals[1:]))
    slopes = []
    for ab in intervals:
        d0,d1 = interval_value(sub,ab)
        assert d0*d1 > 0
        bounds = pmul(interval_value(derivative,ab),(1/(2*denominator*d1),1/(2*denominator*d0)))
        slopes.append(bounds)
    chord_bound = chord_lower_bound(intervals)
    assert chord_bound>0
    minv = min(min(abs(a),abs(b)) for a,b in slopes if a*b>0)
    assert all(a*b>0 for a,b in slopes)
    mids = [(a+b)/2 for a,b in intervals]
    f64 = band_diagnostics(as_array(onsite),as_array(t),8192)
    k = [2*math.atan(float(x)) for x in mids]
    v = [float((a+b)/2) for a,b in slopes]
    assert f64["detected_crossings"]==2*n
    return dict(primitive_integer_polynomial_low_to_high=primitive, sign_change_brackets=[x for x,_ in checks],
                maximum_refined_t_interval_width=float(max(b-a for a,b in intervals)), momenta=k,
                true_slopes_tau=v, minimum_abs_slope_rational_lower=float(minv),
                rigorous_pair_chord_lower_decimal=float(chord_bound),
                minimum_slope_floor_1e18=str(F((minv.numerator*10**18)//minv.denominator,10**18)),
                pair_chord_floor_1e12=str(F((chord_bound.numerator*10**12)//chord_bound.denominator,10**12)),
                float64_mesh=f64, max_eigvalsh_angle_error=max(abs(a-b[0]) for a,b in zip(k,f64["roots"])),
                max_float64_slope_error=max(abs(a-b[2]) for a,b in zip(v,f64["roots"])))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("candidate",type=Path)
    ap.add_argument("literal",type=Path)
    ap.add_argument("green",type=Path)
    ap.add_argument("--output",required=True,type=Path)
    args = ap.parse_args()
    candidate = read_candidate(args.candidate)
    assert candidate["n"]==4 and F(candidate["carrier_mass"])==2
    green = next(x for x in json.loads(args.green.read_text()) if x["n"]==4 and F(x["mass"])==2)
    literal = next(x for x in json.loads(args.literal.read_text())["cases"] if x["inputs"]["n"]==4)
    assert literal["full_fock"] and literal["code_states"]==256
    inputs = literal["inputs"]
    assert inputs["mass"]==2 and inputs["walk_phases_rad"]=={"A":[0,0],"B":[0,0]}
    assert inputs["port"]=={"AB":[-1,0],"BA":[1,0]} and inputs["conversion_phase_rad"]==0
    native = literal["physical_control_projection"]
    exact_profiles = [[F(i,12) for i in row] for row in ((11,8,4,1),(8,4,1),(1,4,8))]
    native_profiles = [[F(v) for v in native[key]] for key in ("p","ell","r")]
    tx = [[(F(v),0) for v in row] for row in green["T"]]
    sx = [[(F(0),F(0))]*4 for _ in range(4)]
    tf = unpack(literal["T_over_alpha4"])
    sf = unpack(literal["combined_onsite_over_alpha4"])
    source = candidate["physical_controls"]
    exact = assemble(source,exact_profiles,tx,sx)
    computed = assemble(source,native_profiles,tf,sf)
    a = resolve(*exact)
    b = resolve(*computed)
    delta_m = as_array([[csum(exact[0][i][j],scale(computed[0][i][j],-1))
                         for j in range(4)] for i in range(4)])
    delta_t = as_array([[csum(tx[i][j],scale(tf[i][j],-1)) for j in range(4)] for i in range(4)])
    record = dict(candidate=args.candidate.name, input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in (args.candidate,args.literal,args.green)}, n=4, physical_controls=source,
                  exact_scalar_and_clock=a, literal_binary64_coefficients=b,
                  code_states=literal["code_states"], T_max_entry_difference=float(np.max(abs(delta_t))),
                  background_profile_max_difference=float(max(abs(i-j) for xs,ys in zip(exact_profiles,native_profiles)
                      for i,j in zip(xs,ys))), onsite_adjustment_max=float(np.max(abs(as_array(sf)))),
                  onsite_antisymmetry_before_averaging=float(np.max(abs(as_array(sf)-as_array(sf).conj().T))),
                  uniform_symbol_discrepancy_upper=float(np.linalg.norm(delta_m,2)+2*np.linalg.norm(delta_t,2)),
                  max_angle_shift_from_literal_projection=max(abs(x-y) for x,y in zip(a["momenta"],b["momenta"])),
                  max_slope_shift_from_literal_projection=max(abs(x-y) for x,y in zip(a["true_slopes_tau"],b["true_slopes_tau"])),
                  scope="Finite leading symbol; tau=lambda^2 g^2/144. k is cell momentum.")
    args.output.write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
