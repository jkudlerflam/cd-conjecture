"""Literal support, phase-equivalence, and selector checks for sparse d=7 seeds.

All bounds in the selector are rational. Magnitudes and basis-dependent cost
ratios in JSON are numerical evaluations of the rational input amplitudes.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import inf, isqrt, nextafter, pi
from pathlib import Path
import cmath
import json
import sys

BASE = Path(__file__).resolve().parent
PRIOR = BASE.parents[1] / 'unbounded_smaller_d_20261128' / 'compression_rules'
sys.path.insert(0, str(PRIOR))
from bond7_chiral import CHARGE, LETTERS, directed_rules

G = F(1,32)
PORT = F(1,128)


@dataclass(frozen=True)
class Seed:
    n: int
    nu: F
    delta: F
    divisor: int  # U=lambda² g²/divisor, in the walk energy unit.
    left: F
    right: F
    k_left: tuple
    k_right: tuple
    twist_sign: int


SEEDS = {
    'n2_one_rail': Seed(2, F(1,2), F(1,2), 216, 0, 1, (1, F(1,8)), (0,0), 1),
    'n3_no_fields': Seed(3, 1, F(1,16), 230, 0, 0, (F(1,1000),3), (0,-5), 1),
    'n3_imaginary_swaps_one_field': Seed(3, 1, F(1,16), 230, F(1,1536), 0, (0,3), (0,-5), 0),
    'n3_collinear_swaps': Seed(3, 1, F(4,27), 24929, -47, 84, (-60,60), (98,-98), -1),
    'n3_small_integers': Seed(3, 1, F(6,31), 16594, -12, 19, (-14,21), (21,-34), 0),
    'n3_balanced': Seed(3, 1, F(1,4), 1200, -F(51,59), F(16,13),
                        (-F(29,32),F(15,17)), (F(29,23),-F(57,40)), 0),
}


def sqrt_bounds(x):
    den=10**18
    x=F(x)
    root=isqrt(x.numerator*den**2//x.denominator)
    return F(root,den),F(root+1,den)


def lower_decimal(x, places=12):
    return (x*10**places).__floor__()/10**places


def selection(seed, unit):
    roots={i:sqrt_bounds(F(i)) for i in (2,3,5)}
    adjacency={2:(F(1),F(1)),3:roots[2],4:tuple((1+r)/2 for r in roots[5]),5:roots[3]}
    b=seed.n+1
    e_upper=(seed.nu-adjacency[b][0])/b
    excess=[(ell, seed.nu-adjacency[ell][1]-ell*e_upper) for ell in (b-1,b+1)]
    sigma = min(-e_upper, *(v for ell, v in excess))
    gamma = min(-e_upper, *(v/ell for ell, v in excess))
    kmax=max(sqrt_bounds(F(x)**2+F(y)**2)[1] for x,y in (seed.k_left,seed.k_right))
    eps=unit*(max(abs(seed.left),abs(seed.right))+kmax)
    margin=sigma*(1-eps/gamma)-2*roots[2][1]*abs(PORT)
    assert G < seed.delta and eps < gamma and margin>0
    return {'sigma_lower':lower_decimal(sigma),'gamma_lower':lower_decimal(gamma),
            'epsilon_upper':nextafter(float(eps), inf),'defect_margin_lower_exact':str(margin),
            'defect_margin_lower':lower_decimal(margin),'compatible_length_multiple':b}


def supports(seed,unit):
    out=[]
    for target,source,w in directed_rules(G,PORT,1,1):
        if source[0] in ('L0','R0'):
            x,y = seed.k_left if source[0]=='L0' else seed.k_right
            w=complex(x,y)*float(unit)
        if w:
            out.append((target,source,complex(w)))
    return out


def transformed_units(terms,sign):
    # theta=sign*pi/8. All phase exponents below are integer multiples of pi/16.
    delta={'A':-1,'B':3,'L1':4}
    def phase(j,x):
        return sign*(2*j*CHARGE[x]+delta.get(x,0))
    values=[]
    for (a,b),(x,y),w in terms:
        if x in ('W','A','B') and y in ('R0','R1') and a in ('L0','L1'):
            bulk=2*CHARGE[x]
        elif (x,y)==('W','W') and (a,b)==('A','B'):
            bulk=4
        elif x in ('L0','R0') and y in ('L1','R1'):
            bulk=-4
        else:
            bulk=0
        for j in range(16):
            nxt=(j+1)%16
            literal=phase(j,a)+phase(nxt,b)-phase(j,x)-phase(nxt,y)
            assert (literal-sign*bulk)%32==0
        values.append(((a,b),(x,y),w*cmath.exp(1j*sign*bulk*pi/16)))
    return values


def components(w):
    # The elementary twists give exact zero components. This relative cutoff
    # only removes the sin/cos floating residual at those quadratures.
    return [abs(a) for a in (w.real,w.imag) if abs(a)>1e-14*abs(w)]


def spread(x):
    return max(x)/min(x)


def cost(terms,onsite,weak_field_energies):
    coeff=[w for _,_,w in terms]
    offq=[u for w in coeff for u in components(w)]
    offm=[abs(w) for w in coeff]
    on=[float(abs(v)) for v in onsite.values() if v]
    sw=[w for _,(x,_),w in terms if x in ('L0','R0')]
    small=[float(abs(x)) for x in weak_field_energies if x]
    weak_q = small + [u for w in sw for u in components(w)]
    weak_m = small + [abs(w) for w in sw]
    trace=sum(onsite.values())/7
    data={'weak_real_hermitian_ratio':spread(weak_q),'weak_complex_modulus_ratio':spread(weak_m),
          'minimal_range':{'offdiagonal_directed':2*len(coeff),'onsite_projectors':len(on),
                           'total_matrix_units':2*len(coeff)+len(on),'offdiagonal_real_quadratures':len(offq),
                           'total_real_terms':len(offq)+len(on),'real_spread':spread(offq+on),
                           'complex_modulus_spread':spread(offm+on)}}
    for key,shift in [('symmetric_split_L0_reference',F(0)),('symmetric_split_traceless',trace)]:
        diag=[(onsite[s]+onsite[t])/2-shift for s,t in product(LETTERS,repeat=2)]
        diag_nonzero=[float(abs(v)) for v in diag if v]
        data[key]={'nonzero_diagonals':len(diag_nonzero),'directed_matrix_units':len(diag_nonzero)+2*len(coeff),
                   'real_terms':len(diag_nonzero)+len(offq),'real_spread':spread(diag_nonzero+offq),
                   'complex_modulus_spread':spread(diag_nonzero+offm)}
    return data


def main():
    report={'scale':'walk=1, K=0','g':str(G),'lambda':str(PORT),'members':{}}
    for name,s in SEEDS.items():
        u=PORT**2*G**2/s.divisor
        onsite = dict.fromkeys(LETTERS, F(0))
        onsite.update(L1=u*s.left, R1=u*s.right, W=F(s.nu), A=s.nu+s.delta, B=s.nu+s.delta)
        terms=supports(s,u)
        row={'U':str(u),'selection':selection(s,u),'literal_basis':cost(terms,onsite,(u*s.left,u*s.right))}
        if s.twist_sign:
            twisted=transformed_units(terms,s.twist_sign)
            row['theta_over_pi']=str(F(s.twist_sign,8))
            row['charge_twisted_basis']=cost(twisted,onsite,(u*s.left,u*s.right))
        report['members'][name]=row
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
