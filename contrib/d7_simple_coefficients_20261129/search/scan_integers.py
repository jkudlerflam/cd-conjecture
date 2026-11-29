"""Round the derived n=3 flat-harmonic curves to a bounded integer search.

Every accepted candidate has one common physical amplitude multiplying six
signed integers. This is a deterministic finite search near the displayed
curves. Its failure to find a given tie would not exclude that tie.
"""
import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import time
import numpy as np
from sparse_band import carrier, flat_curve, inspect, profiles


def six_changes(t, controls):
    """Check all six alternating determinant signs on k=j*pi/3."""
    _, p, l, r = profiles(3)
    ul, ur, rl, il, rr, ir = controls.T
    diag = ur[:, None] + (ul-ur)[:, None]*p
    off = ((rl+1j*il)[:, None]*l + (rr+1j*ir)[:, None]*r)
    signs = []
    for k in range(6):
        z = np.exp(1j*np.pi*k/3)
        h = z*t+z.conjugate()*t.T
        a, b, c = (diag + h.diagonal().real).T
        u, v = (off + [h[0,1], h[1,2]]).T
        w = h[0,2]
        det = (a*b*c-a*abs(v)**2-b*abs(w)**2-c*abs(u)**2
               +2*(u*v*w.conjugate()).real)
        signs.append(np.sign(det)*(-1)**k)
    return np.all(np.array(signs) == signs[0], axis=0)


def mass_scan(delta, args, records, counters):
    m = (1+math.sqrt(5))/2+float(delta)
    t = carrier(3,m)
    clock_scale = profiles(3)[0][0]**2
    amplitudes = np.linspace(.03, 3, args.steps)
    curves = np.array(list(flat_curve(m, amplitudes)))
    if not len(curves):
        return
    absval = abs(curves)
    centres = curves[absval.max(axis=1) < 1.15*args.ratio*absval.min(axis=1)]
    counters['curve_centres'] += len(centres)
    if not len(centres):
        return
    ticks = np.arange(1,args.integer+1)
    for start in range(0,len(centres),64):
        c = centres[start:start+64]
        # Im kL is positive by the convention in flat_curve.
        signed = np.rint((c/c[:,3:4])[:,None,:]*ticks[None,:,None]).astype(int)
        den = np.rint(ticks[None,:]/(clock_scale*c[:,3:4])).astype(int).reshape(-1)
        signed = signed.reshape(-1,6)
        counters['rounded_tuples'] += len(signed)
        magnitudes = abs(signed)
        eligible = (den>0) & (magnitudes.max(axis=1) <= args.ratio*magnitudes.min(axis=1))
        signed, den = signed[eligible], den[eligible]
        passing = six_changes(t,signed/(clock_scale*den[:,None]))
        counters['six_alternating'] += int(np.count_nonzero(passing))
        for vec, denom in zip(signed[passing], den[passing]):
            common = int(np.gcd.reduce(abs(vec)))
            q = tuple(map(int,vec//common))
            unit = Fraction(common,int(denom))
            magnitudes = tuple(map(abs,q))
            ratio = max(magnitudes)/min(magnitudes)
            distinct = len(set(magnitudes))
            keys = {'small_integers': (max(magnitudes),distinct,ratio),
                    'most_ties': (distinct,max(magnitudes),ratio),
                    'small_ratio': (ratio,max(magnitudes),distinct)}
            if all(name in records and key>records[name][0][:-1] for name,key in keys.items()):
                continue
            res = inspect(t, np.array(q)*float(unit), units='lambda2g2')
            assert res is not None
            if res['pair_chord'] < args.chord:
                continue
            for name,key in keys.items():
                ranked = (*key,-res['pair_chord'])
                if name not in records or ranked < records[name][0]:
                    details = dict(Delta=str(delta), physical_lambda2g2_unit=str(unit),
                                   integers=q, weak_quadrature_ratio=ratio,
                                   pair_chord=res['pair_chord'],
                                   min_abs_slope_tau=res['min_abs_slope_tau'],
                                   max_eigenvalue_residual_tau=res['max_eigenvalue_residual_tau'])
                    records[name] = ranked, details


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--den',type=int,default=24,help='largest carrier-gap denominator')
    parser.add_argument('--steps',type=int,default=256)
    parser.add_argument('--integer',type=int,default=100,help='largest Im(kL) multiplier tried')
    parser.add_argument('--ratio',type=float,default=3)
    parser.add_argument('--chord',type=float,default=.015)
    parser.add_argument('--deltas',help='override mass scan with comma-separated rational gaps')
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    if min(args.steps,args.integer,args.den)<1:
        parser.error('den, steps and integer must be positive')
    if args.deltas:
        gaps = list(map(Fraction,args.deltas.split(',')))
    else:
        gaps = sorted({Fraction(p,q) for q in range(1,args.den+1) for p in range(1,q+1)
                       if Fraction(1,16)<=Fraction(p,q)<=Fraction(1,2)})
    start = time.perf_counter()
    counters = dict(curve_centres=0, rounded_tuples=0, six_alternating=0)
    records = {}
    for delta in gaps:
        mass_scan(delta,args,records,counters)
    result = dict(scope='Strictly finite n=3 leading-symbol search on a subset of the control space',
                  seed=None, order=['uL','uR','Re kL','Im kL','Re kR','Im kR'],
                  gap_count=len(gaps), minimum_gap=str(min(gaps)), maximum_gap=str(max(gaps)),
                  amplitude_grid=[.03,3,args.steps], max_Im_kL_integer=args.integer,
                  weak_ratio_cap=args.ratio, pair_chord_floor=args.chord, counts=counters,
                  best={name:value[1] for name,value in records.items()},
                  runtime_seconds=time.perf_counter()-start)
    encoded = json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.write_text(encoded)
    print(encoded,end='')


if __name__=='__main__':
    main()
