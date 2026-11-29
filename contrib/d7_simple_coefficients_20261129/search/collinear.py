"""Focused integer screen for collinear, opposite LL/RR swaps.

The weak physical vector is U*(A,B,-a*q,b*q,a*p,-b*p). We sample small
integer p,q and a few common complex directions. Two linear determinant
conditions predict A,B. Vieta's necessary conditions then restrict U.
"""
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path
import time
import numpy as np
from sparse_band import carrier, inspect, profiles


def cofactor(t):
    return np.stack([np.cross(t[..., (i+1)%3, :], t[..., (i+2)%3, :])
                     for i in range(3)], axis=-2)


def field_targets(t, c, q, p, a):
    _, passed, l, r = profiles(3)
    f0, f1 = (q[:,None]*l-p[:,None]*r).T
    a00, a01 = c.diagonal() @ passed, c.diagonal() @ (1-passed)
    g0, g1 = f0*(t[0,1]-t[1,0]), f1*(t[1,2]-t[2,1])
    a10, a11 = g0*passed[2]+g1*passed[0], g0*(1-passed[2])+g1*(1-passed[0])
    b0 = a*((c[0,1]+c[1,0])*f0+(c[1,2]+c[2,1])*f1)
    b1 = 2*a*(t[2,0]-t[0,2])*f0*f1
    det = a00*a11-a01*a10
    return (b0*a11-b1*a01)/det, (a00*b1-a10*b0)/det


def coefficients(t, vec):
    _, passed, l, r = profiles(3)
    ul, ur, lr, li, rr, ri = vec.T
    diag = ul[:,None]*passed+ur[:,None]*(1-passed)
    off = (lr+1j*li)[:,None]*l+(rr+1j*ri)[:,None]*r
    m = np.zeros((len(vec),3,3),complex)
    for i in range(3):
        m[:,i,i] = diag[:,i]
    for i in range(2):
        m[:,i,i+1], m[:,i+1,i] = off[:,i], off[:,i].conj()
    c = cofactor(t)
    linear = cofactor(t+t.T)-c-c.T
    d = np.linalg.det(m).real
    l0 = np.einsum('ijk,jk->i',m,linear).real
    q1 = np.einsum('ijk,jk->i',cofactor(m),t)
    c2 = np.einsum('ijk,jk->i',m,c)
    return d,l0,q1,c2


def scan_mass(delta, args, records, counts):
    m = (1+math.sqrt(5))/2+float(delta)
    hopping = carrier(3,m)
    h = np.max(abs(hopping))
    t = hopping/h
    c = cofactor(t)
    d3 = np.linalg.det(t)
    c10 = np.sum(c*t.T)
    _, _, l, r = profiles(3)
    im2 = np.array([c[0,1]-c[1,0],c[1,2]-c[2,1]])
    centre = (im2@l)/(im2@r)
    q = np.repeat(np.arange(1,args.integer+1),3)
    p = np.rint(q*centre).astype(int)+np.tile([-1,0,1],len(q)//3)
    phys_scale = h*profiles(3)[0][0]**2
    for a,b in [(1,1),(1,2),(2,1),(1,3),(3,1)]:
        valid = (p>0) & (np.maximum(p,q)*max(a,b)<=args.integer)
        pp, qq = p[valid], q[valid]
        if not len(pp):
            continue
        ul, ur = field_targets(t,c,qq,pp,a)
        ul, ur = np.rint(ul).astype(int), np.rint(ur).astype(int)
        near = np.array([[i,j] for i in [-1,0,1] for j in [-1,0,1]])
        vec = np.stack(np.broadcast_arrays(
            ul[:,None]+near[:,0],ur[:,None]+near[:,1],-a*qq[:,None],
            b*qq[:,None],a*pp[:,None],-b*pp[:,None]),axis=-1).reshape(-1,6)
        vec = vec[np.max(np.abs(vec),axis=1)<=args.integer]
        counts['shapes'] += len(vec)
        if not len(vec):
            continue
        d,l0,q1,c2 = coefficients(t,vec)
        # c1=c10+s^2 q1; c2(s)=s c2 for the normalized symbol.
        # All six roots unimodular imply the binomial coefficient bounds.
        positive = q1.real < 0
        assert c10 > 15*abs(d3)
        vec,d,l0,q1,c2 = (x[positive] for x in (vec,d,l0,q1,c2))
        lo2, hi2 = (c10-15*abs(d3))/(-q1.real), (c10+15*abs(d3))/(-q1.real)
        a0,b0 = l0+lo2*d, l0+hi2*d
        low0 = np.where(a0*b0<=0,0,np.minimum(abs(a0),abs(b0)))
        good = ((np.sqrt(lo2)*abs(c2)<=6*abs(d3)) &
                (lo2*abs(q1.imag)<=15*abs(d3)) &
                (np.sqrt(lo2)*low0<=20*abs(d3)))
        counts['vieta_candidates'] += int(sum(good))
        for v,dc,lc,qc,hc,lo,hi in zip(vec[good],d[good],l0[good],q1[good],
                                       c2[good],lo2[good],hi2[good]):
            # Select a single rational physical scale 1/N per sample.
            denom = np.unique(np.rint(1/(phys_scale*np.sqrt(np.linspace(lo,hi,193)))).astype(int))
            denom = denom[denom>0]
            s = 1/(denom*phys_scale)
            z = np.exp(2j*np.pi*np.arange(48)/48)
            vals = ((s*lc+s**3*dc)[:,None]+2*(d3*z**3+(s*hc)[:,None]*z**2+
                   (c10+s**2*qc)[:,None]*z).real)
            sign_changes = ((vals*np.roll(vals,1,axis=1))<0).sum(axis=1)
            counts['six_changes'] += int(np.count_nonzero(sign_changes==6))
            for den in denom[sign_changes==6]:
                common = int(np.gcd.reduce(abs(v)))
                unit, ints = F(common,int(den)), tuple(map(int,v//common))
                absolute = tuple(map(abs,ints))
                distinct = len(set(absolute))
                key = (max(absolute),distinct,delta.denominator)
                key2 = (distinct,max(absolute),delta.denominator)
                if ('small' in records and 'ties' in records and
                    key>records['small'][0][:-1] and key2>records['ties'][0][:-1]):
                    continue
                res = inspect(hopping, np.array(ints)*float(unit), units='lambda2g2')
                assert res is not None
                if res['pair_chord']<args.chord:
                    continue
                for name,rank in [('small',key),('ties',key2)]:
                    rank = (*rank,-res['pair_chord'])
                    if name not in records or rank<records[name][0]:
                        nonzero = [i for i in absolute if i]
                        data = dict(Delta=str(delta),physical_lambda2g2_unit=str(unit),integers=ints,
                                    phase=[-a,b], weak_quadrature_ratio=max(nonzero)/min(nonzero),
                                    pair_chord=res['pair_chord'],min_abs_slope_tau=res['min_abs_slope_tau'],
                                    max_eigenvalue_residual_tau=res['max_eigenvalue_residual_tau'])
                        records[name] = rank,data


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--den',type=int,default=48)
    p.add_argument('--integer',type=int,default=32)
    p.add_argument('--chord',type=float,default=.015)
    p.add_argument('--deltas',help='comma-separated gaps for focused reproduction')
    p.add_argument('--output',type=Path)
    args = p.parse_args()
    gaps = (sorted({F(i,j) for j in range(1,args.den+1) for i in range(1,j+1)
                    if F(1,32)<=F(i,j)<=F(1,2)}) if not args.deltas else
            list(map(F,args.deltas.split(','))))
    records,counts = {},dict(shapes=0,vieta_candidates=0,six_changes=0)
    start = time.perf_counter()
    for delta in gaps:
        scan_mass(delta,args,records,counts)
    result = dict(scope='Finite near-collinear opposite-swap shape/rational mass and scale screen',
                  seed=None,Den=args.den,gap_count=len(gaps),maximum_integer=args.integer,
                  chord_floor=args.chord,counts=counts,best={n:x[1] for n,x in records.items()},
                  runtime_seconds=time.perf_counter()-start)
    data = json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.write_text(data)
    print(data,end='')


if __name__=='__main__':
    main()
