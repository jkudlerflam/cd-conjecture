"""Rigorous finite-conversion quadratic-band certificates by physical residuals.

SciPy proposes a real solution. Every certification step after conversion
to dyadic integers is exact in the quadratic field or a rational enclosure.
"""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from certify import (clock, cprod, det, endpoint_gap, evaluate, interval_evaluate, margins, nice_floor, numerator,
                     phase_discs, physical_background, polynomial_data, separation,
                     strict_change, tight_root_boxes)
from literal_reduction import grid_green, signed_walk_gauge
from quadratic_field import approximate, bounds


def maxabs(value):
    return max(map(abs,bounds(value)))


def charge_sector(n, mass, positions, green, charge):
    payloads = [b for b in range(1<<(2*n)) if b.bit_count() == charge]
    states = []
    for heads in product('AB', repeat=2):
        for bits in range(1<<(2*n)):
            if 2*bits.bit_count() + heads.count('B') - heads.count('A') == 2*charge:
                states.extend((heads,bits,p) for p in positions)
    index = {s:i for i,s in enumerate(states)}
    walks, conversions = [[] for _ in states], [[] for _ in states]
    rhs = [[Q(0) for _ in payloads] for _ in states]
    endpoint = (n,0)
    corner = green[positions.index(endpoint)]
    for col, (heads,bits,pos) in enumerate(states):
        for cell, (h,p) in enumerate(zip(heads,pos)):
            if p == n:
                continue
            mask = 1 << (n*cell+p)
            next_pos = list(pos)
            next_pos[cell] += 1
            row = index[heads,bits,tuple(next_pos)]
            weight = 1 if h == 'A' and bits & mask else -1
            walks[row].append((col,weight))
            walks[col].append((row,weight))
            if heads[0] != heads[1] and (h == 'A') == bool(bits & mask):
                to = list(heads)
                to[cell] = 'B' if h == 'A' else 'A'
                row = index[tuple(to),bits^mask,pos]
                conversions[row].append(col)
                conversions[col].append(row)
                port = 1 if heads == ('B','A') else -1
                sign = signed_walk_gauge(n,heads,bits,pos)*signed_walk_gauge(n,heads,bits,endpoint)
                rhs[row][payloads.index(bits)] += port*sign*corner[positions.index(pos)]
    return walks, conversions, rhs


def variational(sector, mass, delta, g):
    walks, conversions, rhs = sector
    size, cols = len(rhs), len(rhs[0])
    row, col, labels = [], [], []
    for i in range(size):
        row.append(i); col.append(i); labels.append(2*approximate(mass))
        for j,w in walks[i]:
            row.append(i); col.append(j); labels.append(w)
        for j in conversions[i]:
            row.append(i); col.append(j); labels.append(float(g))
    a = coo_matrix((labels,(row,col)), shape=(size,size)).tocsc()
    candidate = splu(a).solve(np.array([[approximate(x) for x in v] for v in rhs]))
    scale = 1<<48
    integers = [[int(round(x*scale)) for x in v] for v in candidate]
    residual = []
    for i in range(size):
        values = []
        for k in range(cols):
            walk = sum(w*integers[j][k] for j,w in walks[i])
            conversion = sum(integers[j][k] for j in conversions[i])
            values.append(rhs[i][k]*scale - 2*mass*integers[i][k] - walk - g*conversion)
        residual.append(values)
    # For Z=integers/scale and R=Y-Ag Z, normalized exact coefficient is
    # -Y^T Z - Z^T R - R^T Ag^-1 R. The last matrix lies in [-eta I,0].
    gram = [[-sum(rhs[i][j]*integers[i][k]*scale + integers[i][j]*residual[i][k]
                  for i in range(size)) / (scale*scale) for k in range(cols)] for j in range(cols)]
    assert all(gram[i][j] == gram[j][i] for i in range(cols) for j in range(cols))
    peak = max(maxabs(x) for v in residual for x in v)/scale
    eta = size*cols*peak**2 / (2*(delta-abs(g)))
    return gram, eta, peak


def chart_counts(onsite, t, perturb):
    n = len(t)
    norm = max(sum(maxabs(a)+maxabs(b)+maxabs(t[i][j])+maxabs(t[j][i])
                   for j,(a,b) in enumerate(r)) for i,r in enumerate(onsite))
    change = 2**n*((norm+perturb)**n - norm**n)
    # det H(k) is trigonometric of degree <=n. The absolute error of each
    # Fourier coefficient is <= the uniform real-momentum error. Thus the
    # derivative error in k costs at most sum_{j=-n}^n |j| = n(n+1).
    # For D(t)=(1+t^2)^n det H, |t|<=1 gives a derivative error <=
    # n(n+2) times the uniform numerator error used above.
    derivative_change = n*(n+2)*change
    min_det, count, root_boxes = None, 0, []
    for sign in (1,-1):
        signed = [[sign*v for v in r] for r in t]
        p,_ = polynomial_data(onsite,signed)
        dp=[j*x for j,x in enumerate(p) if j]
        todo = [(Q(-1),Q(1))]
        while todo:
            a,b = todo.pop()
            lo,hi = interval_evaluate(p,(a,b))
            if lo > change or hi < -change:
                margin = (min(abs(lo),abs(hi)) - change)/2**n
                min_det = margin if min_det is None else min(min_det,margin)
                count += 1
                continue
            dlow,dhigh = interval_evaluate(dp,(a,b))
            if dlow > derivative_change or dhigh < -derivative_change:
                # Strict monotonicity of the true numerator over the full
                # interval permits either zero or exactly one simple root.
                left,right = [bounds(evaluate(p,x)) for x in (a,b)]
                assert all(l>change or h< -change for l,h in (left,right))
                if (left[0]>0)!=(right[0]>0):
                    positive = left[0]>0
                    while b-a > Q(1,10**10):
                        mid=(a+b)/2
                        lower,upper=bounds(evaluate(p,mid))
                        assert lower>change or upper < -change
                        if (lower>0)==positive:
                            a=mid
                        else:
                            b=mid
                    root_boxes.append((sign,a,b))
                else:
                    endpoint_floor=min(min(abs(l),abs(h)) for l,h in (left,right))
                    margin=(endpoint_floor-change)/2**n
                    min_det=margin if min_det is None else min(min_det,margin)
                count+=1
                continue
            assert b-a > Q(1,2**18), "chart subdivision did not exclude a zero"
            mid = (a+b)/2
            todo.extend([(a,mid),(mid,b)])
    if not root_boxes:
        return dict(root_count=0,covered_intervals=count,global_abs_det_lower=str(nice_floor(min_det)))
    discs=[]
    for sign,a,b in root_boxes:
        (z,r),=phase_discs([(a,b)])
        discs.append(((sign*z[0],sign*z[1]),r))
    pairs=[(cprod(z1,z2),r1+r2) for i,(z1,r1) in enumerate(discs) for z2,r2 in discs[i:]]
    gap=separation(pairs)
    assert gap>0
    return dict(root_count=len(discs),all_simple=True,covered_intervals=count,
                signed_chart_t_boxes=[[s,str(a),str(b)] for s,a,b in root_boxes],
                pair_chord_lower=str(nice_floor(gap)),pair_chord_lower_decimal=float(gap))


def all_roots(onsite,hopping,perturb):
    n = len(hopping)
    poly,_ = polynomial_data(onsite,hopping)
    tight = tight_root_boxes(poly)
    boxes = []
    for lo,hi in tight:
        t = (lo+hi)/2
        rad = (1+t*t)*Q(1,10**10)
        boxes.append((lo-rad,hi+rad))
    assert len(boxes)==2*n and all(strict_change(poly,l,r) for l,r in boxes)
    assert all(a[1]<b[0] for a,b in zip(boxes,boxes[1:]))
    margin = min(endpoint_gap(onsite,hopping,t) for pair in boxes for t in pair)
    assert margin > perturb
    root,pair = margins(boxes)
    assert min(root,pair)>0
    return dict(root_count=2*n,all_simple=True,t_boxes=[[str(a),str(b)] for a,b in boxes],
                pair_chord_lower=str(nice_floor(pair)),pair_chord_lower_decimal=float(pair),
                crossing_endpoint_gap_lower=str(nice_floor(margin)))


def broad_certificate(onsite,t,certificate,perturb):
    signed = certificate.get('signed_chart_t_boxes')
    if signed is None:
        signed = [(1,a,b) for a,b in certificate['t_boxes']]
    narrow=[(s,Q(a),Q(b)) for s,a,b in signed]

    def signed_margins(boxes):
        discs=[]
        for s,a,b in boxes:
            (z,r),=phase_discs([(a,b)])
            discs.append(((s*z[0],s*z[1]),r))
        products=[(cprod(z1,z2),r1+r2) for i,(z1,r1) in enumerate(discs) for z2,r2 in discs[i:]]
        return separation(discs),separation(products)

    root,pair=signed_margins(narrow)
    mids=[(a+b)/2 for _,a,b in narrow]
    shift=nice_floor(min(pair/12,root/8,1/(4*max(Q(1),*map(abs,mids)))))
    broad=[(s,(m-shift)/(1+m*shift),(m+shift)/(1-m*shift)) for (s,_,_),m in zip(narrow,mids)]
    gap=None
    for s,a,b in broad:
        hs=[[s*x for x in row] for row in t]
        left=det(numerator(a,onsite,hs))[0]
        right=det(numerator(b,onsite,hs))[0]
        assert left!=0 and right!=0 and (left>0)!=(right>0)
        for x in (a,b):
            g=endpoint_gap(onsite,hs,x)-perturb
            gap=g if gap is None else min(gap,g)
    root,pair=signed_margins(broad)
    assert min(root,pair,gap)>0
    return dict(broad_signed_chart_boxes=[[s,str(a),str(b)] for s,a,b in broad],
                actual_endpoint_gap_lower_tau=str(nice_floor(gap)),
                broad_pair_chord_lower=str(nice_floor(pair)),
                continuation_scope='Full branch count for extremal 2n; at least bracketed roots for partial counts.')


def main():
    root=Path(__file__).resolve().parent
    definitions=json.loads((root/'candidates.json').read_text())
    cases = {'tied_n3': [0,4,6,6], 'field_free_n3': [0,0,2,6],
             'small_integers_n3': [0,6,6,6], 'balanced_n3': [0,6,6,6],
             'single_rail_n2': [4,4,4,4]}
    output = {}
    for name, points in cases.items():
        d=definitions[name]
        n,delta=d['n'],Q(d['delta'])
        offset,weights=clock(n)
        mass=offset+delta
        p,r = grid_green(n,mass)
        sectors=[charge_sector(n,mass,p,r,k) for k in (0,1)]
        unit=Q(d['scale'])
        if d['unit']=='P':
            unit/=weights[0]**2
        fields={s:unit*Q(x) for s,x in zip('LR',d['fields'])}
        swaps={s:tuple(unit*Q(x) for x in v) for s,v in zip('LR',d['swaps'])}
        bg,_=physical_background(n,weights,fields,swaps)
        results=[]
        for divisor, count in zip((32,128,512,2048),points,strict=True):
            g=Q(1,divisor)
            assert abs(g)<delta
            (vac,e0,r0),(one,e1,r1)=[variational(s,mass,delta,g) for s in sectors]
            h=[[v-vac[0][0]*int(i==j) for j,v in enumerate(row)] for i,row in enumerate(one)]
            onsite=[[(bg[i][j][0]+h[i][j]+h[n+i][n+j],bg[i][j][1])
                     for j in range(n)] for i in range(n)]
            hop=[row[n:] for row in h[:n]]
            perturb=2*max(e0,e1)
            certificate=all_roots(onsite,hop,perturb) if count==2*n else chart_counts(onsite,hop,perturb)
            assert certificate['root_count']==count
            if count:
                certificate.update(broad_certificate(onsite,hop,certificate,perturb))
            results.append(dict(g=str(g),absolute_linear_residual_max=float(max(r0,r1)),
                certified_symbol_error_upper=float(perturb),**certificate))
        output[name]=results
        print(name,[(d['g'],d['root_count']) for d in results],flush=True)
    (root/'finite_certificates.json').write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':
    main()
