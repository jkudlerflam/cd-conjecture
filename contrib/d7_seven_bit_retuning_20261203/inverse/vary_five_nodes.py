"""Refit all five physical reciprocal roots and inspect the remaining quadratic.

Targets include single-side clusters, asymmetric sets, and reproducible
uniformly sampled sets in cosine space. The root count on each reported
five-node branch is numerical.
"""
import argparse
import json
from pathlib import Path
import random

from flint import arb as A
from size_continuation import SizePath, column, ctx


def targets(count, seed):
    sets = [[-.999, -.998, -.997, -.996, -.995],
            [.995, .996, .997, .998, .999],
            [-.97, -.96, -.95, -.94, .98],
            [-.98, .94, .95, .96, .97],
            [-.97, -.96, .94, .95, .96],
            [-.95, -.94, -.93, .95, .96],
            [-.01, -.005, 0, .005, .01],
            [-.98, -.41, -.03, .32, .95]]
    rng=random.Random(seed)
    while len(sets)<count:
        nodes=sorted(rng.uniform(-.995,.995) for _ in range(5))
        if min(b-a for a,b in zip(nodes,nodes[1:]))>.008:
            sets.append(nodes)
    return sets[:count]


def scan(anchors,count,seed):
    samples=targets(count,seed)
    record=[]
    for anchor in anchors:
        y=column([A(v) for v in anchor['normalized']])
        original=[abs(float(c)) for c in anchor['other_real_cosines']]
        smallest,largest=None,None
        failed=0
        nonreal_quadratics=0
        extra_pairs=0
        worst_remainder=0.
        for target in samples:
            path=SizePath(0,2,nodes=[A(str(x)) for x in target])
            try:
                end,_,_,_=path.refine(A(1),y,allowed=14)
                diag=path.diagnostics(A(1),end)
            except (ValueError,ZeroDivisionError):
                failed+=1
                continue
            quotient_scale=max(abs(float(x)) for x in diag['quotient'])
            worst_remainder=max(worst_remainder,diag['largest_remainder']/quotient_scale)
            extra=[abs(float(c)) for c in diag['other_real_cosines']]
            if not extra:
                nonreal_quadratics+=1
                continue
            a=min(extra)
            if a<=1:
                extra_pairs+=1
            row=dict(target=target,other_real_cosines=diag['other_real_cosines'],
                     mass=diag['mass'],real_controls=diag['real_controls'])
            if smallest is None or a<smallest[0]:
                smallest=(a,row)
            if largest is None or a>largest[0]:
                largest=(a,row)
        record.append(dict(anchor_mass=anchor['mass'],original_other=original,
                           targets=len(samples),failed=failed,
                           nonreal_quadratics=nonreal_quadratics,
                           samples_with_an_extra_pair=extra_pairs,
                           maximum_relative_division_remainder=worst_remainder,
                           minimum=None if smallest is None else smallest[1],
                           maximum=None if largest is None else largest[1]))
        print(anchor['mass'][:14],len(samples)-failed,
              None if smallest is None else smallest[0],flush=True)
    return record


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('--low-brackets',type=Path,
                   help='include the lowest-mass four-node bracket as a seventh seed')
    p.add_argument('--count',type=int,default=48)
    p.add_argument('--seed',type=int,default=7045)
    p.add_argument('--bits',type=int,default=256)
    p.add_argument('--output',required=True,type=Path)
    args=p.parse_args()
    ctx.prec=args.bits
    anchors=json.loads(args.input.read_text())['refined']
    if args.low_brackets:
        from four_node_check import check
        lowest=min(json.loads(args.low_brackets.read_text()),key=lambda r:float(r['mass']))
        basis=check([lowest])[0]
        path=SizePath(0,2)
        x=column([A(s) for s in basis['normalized']])
        sol,_,_,_=path.refine(A(1),x)
        anchors.append(path.diagnostics(A(1),sol))
    result=scan(anchors,args.count,args.seed)
    args.output.write_text(json.dumps(dict(bits=args.bits,seed=args.seed,branches=result),indent=2)+'\n')


if __name__=='__main__':
    main()
