"""Refit the fourth Chebyshev nodes and x=0 at each saved bracket midpoint."""
import argparse
import json
from pathlib import Path
from flint import arb as A

from size_continuation import SizePath, cheb_nodes, column, ctx


def check(rows):
    path=SizePath(0,2,nodes=cheb_nodes(4)+[A(0)])
    output=[]
    for row in rows:
        lo,hi=([A(str(v)) for v in row[key]] for key in ('low','high'))
        x=column([(u+v)/2 for u,v in zip(lo,hi)])
        sol,_,_,_=path.refine(A(1),x,allowed=24)
        report=path.diagnostics(A(1),sol)
        assert abs(float(report['mass'])-float(row['mass']))<1e-12
        assert all(abs(float(v)/float(w)-1)<1e-10 for v,w in
                   zip(report['other_real_cosines'],row['other_real_cosines']))
        output.append(report)
    return output


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('brackets',type=Path)
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    ctx.prec=256
    rows=check(json.loads(args.brackets.read_text()))
    if args.output:
        args.output.write_text(json.dumps(dict(refined=rows),indent=2)+'\n')
    for row in rows:
        print(row['mass'][:14],row['other_real_cosines'])
