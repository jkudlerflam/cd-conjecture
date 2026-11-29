"""Independent row-multilinearity check of the n=3 sparse phase bound."""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

from certify import clock, det, physical_background
from literal_reduction import literal_reduction
from quadratic_field import bounds


def minabs(z):
    lo,hi=bounds(z)
    assert lo*hi>0
    return min(abs(lo),abs(hi))


def maxabs(z):
    return max(abs(x) for x in bounds(z))


def main():
    offset,weights=clock(3)
    hop,_=literal_reduction(3,offset+Q(1,16))
    t=[[(x,Q(0)) for x in row] for row in hop]
    tt=[list(row) for row in zip(*t)]
    leading=det(t)[0]
    fields={'L':Q(0),'R':Q(0)}

    def bg(lr, li, rr, ri):
        return physical_background(3,weights,fields,{'L':(lr,li),'R':(rr,ri)})[0]

    def coefficient(m, j):
        # Normalize det[T+s M+s² Tᵀ] by det T and collect s^j.
        per_row=(t,m,tt)
        re,im=Q(0),Q(0)
        for choice in product((0,1,2),repeat=3):
            if sum(choice)==j:
                a,b=det([per_row[c][i] for i,c in enumerate(choice)])
                re+=a
                im+=b
        return re/leading,im/leading

    b,c = bg(0,1,0,0),bg(0,0,0,1)
    zero=bg(0,0,0,0)
    b0=coefficient(zero,2)[0]
    ax=coefficient(b,1)[1]
    ay=coefficient(c,1)[1]
    ratio=-ax/ay
    error=Q(6)/minabs(ay)
    axis=bg(0,1,0,ratio)
    q_axis=coefficient(axis,2)[0]-b0
    q_c=coefficient(c,2)[0]-b0
    q_mix=coefficient(bg(0,1,0,ratio+1),2)[0]-b0-q_axis-q_c
    rows=[]
    for l,r,expected in ((1,0,325),(0,1,225)):
        a=bg(l,0,r,0)
        # det M=0 for all these zero-diagonal tridiagonal M. The middle
        # coefficient is therefore real-linear, and vanishes on both iB,iC.
        assert coefficient(b,3)[0]==coefficient(c,3)[0]==0
        assert coefficient(a,3)[1]==0
        xcap=min(Q(6)/minabs(coefficient(a,1)[0]),Q(20)/minabs(coefficient(a,3)[0]))
        qa=coefficient(a,2)[0]-b0
        s=Q(127,200)
        permitted=maxabs(qa)*xcap**2+maxabs(q_axis)*s*s+maxabs(q_mix)*s*error+maxabs(q_c)*error**2
        lower=bounds(b0)[0]-permitted
        assert lower>15
        kR=minabs(ratio)*s-error
        spread=kR/xcap
        assert spread>expected
        rows.append(dict(real_swap='LL' if l else 'RR',abs_real_upper=float(xcap),
            abs_Im_kL_strictly_above=str(s),abs_Im_kR_lower=float(kR),
            weak_quadrature_spread_floor=expected,sharper_spread_floor=float(spread),
            normalized_real_a4_lower_if_abs_Im_kL_at_most_127_over_200=float(lower)))
    result=dict(n=3,delta='1/16',fields_zero=True,one_real_swap_quadrature=True,
                independent_imaginary_swaps=True,rows=rows)
    dest=Path(__file__).with_suffix('.json')
    dest.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
