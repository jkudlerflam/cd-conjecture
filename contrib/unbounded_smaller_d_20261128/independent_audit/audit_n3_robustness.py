#!/usr/bin/env python3
"""Independently recheck the supplied conservative six-control n=3 box.

The candidate supplies only the exact box/brackets as inputs.  The
determinant, perturbation budget and chord comparisons are rebuilt here.
"""
from fractions import Fraction as F
import itertools
import json
from pathlib import Path

from audit_n3_controls import polynomial_from_symbol, evaluate


def main():
    here=Path(__file__).resolve().parent
    own=json.loads((here/'audit_n3_controls.json').read_text())
    candidate=json.loads((here.parent/'candidate_checks/exact_seed7_n3.json').read_text())
    supplied=candidate['six_real_control_box']
    t=[[F(x) for x in row] for row in own['T_exact']]
    m=[[(F(z['real']),F(z['imag'])) for z in row] for row in own['M_exact']]
    poly=polynomial_from_symbol(t,m)
    boxes=[tuple(map(F,pair)) for pair in supplied['t_brackets']]
    epsilon=F(supplied['independent_absolute_halfwidth'])
    mnorm=max(sum(abs(re)+abs(im) for re,im in row) for row in m)
    tnorm=max(max(sum(abs(x) for x in row) for row in t),
              max(sum(abs(t[i][j]) for i in range(3)) for j in range(3)))
    hnorm=mnorm+2*tnorm
    # |delta diag|<=2epsilon.  Each complex off-diagonal changes by
    # <2epsilon; the Hermitian row norm is therefore <=6epsilon.
    enorm=6*epsilon
    error=(hnorm+enorm)**3-hnorm**3
    endpoints=[]
    for lo,hi in boxes:
        assert evaluate(poly,lo)*evaluate(poly,hi)<0
        endpoints.extend(abs(evaluate(poly,q)/(1+q*q)**3) for q in (lo,hi))
    assert all(boxes[i][1]<boxes[i+1][0] for i in range(5))
    assert min(endpoints)>error
    # Six preserved sign changes exhaust the degree-six determinant.
    z=[]
    for lo,hi in boxes:
        q=(lo+hi)/2
        z.append(((1-q*q)/(1+q*q),2*q/(1+q*q),hi-lo))
    products=[]
    for i in range(6):
        for j in range(i,6):
            x,y,r=z[i];xx,yy,rr=z[j]
            products.append((x*xx-y*yy,x*yy+y*xx,r+rr))
    floor=F(1,40)
    for (x,y,r),(xx,yy,rr) in itertools.combinations(products,2):
        assert (x-xx)**2+(y-yy)**2>(floor+r+rr)**2
    result=dict(
        scope='Conservative sufficient six-control leading-symbol box, fixed mass two; not necessary tuning',
        independent_absolute_control_halfwidth=str(epsilon),controls=supplied['controls'],
        norm_bound=str(hnorm),perturbation_norm_bound=str(enorm),
        endpoint_determinant_margin=str(min(endpoints)),
        determinant_perturbation_bound=str(error),
        endpoint_determinant_margin_decimal=float(min(endpoints)),
        determinant_perturbation_bound_decimal=float(error),
        six_simple_roots_throughout_box=True,
        all_21_pair_sum_chords_exactly_greater_than=str(floor),
        author_sharper_chord_bound_source_audited=supplied['pair_sum_chord_lower_bound_decimal'],
        limitations='No hopping/mass variation, finite-port or higher-conversion errors, interacting IR or arbitrary-n conclusion.',
    )
    encoded=json.dumps(result,indent=2)+'\n'
    (here/'audit_n3_robustness.json').write_text(encoded)
    print(encoded,end='')


if __name__=='__main__':main()
