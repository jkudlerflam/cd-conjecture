"""Test six fitted nodes under a bounded interpolation from six to seven bits.

The auxiliary inserted orbital and interpolated matrices are a numerical
continuation. Only t=1 is the physical seven-bit WR1 symbol.
"""

import argparse
import json
from pathlib import Path

from fit6 import A, Mat, carrier, column, ctx, mass_threshold, node_set, number, real_coordinates
from size_continuation import SizePath, embed


def readout(n):
    weights = [2*((i+1)*A.pi()/(n+2)).sin()**2/(n+2) for i in range(n)]
    return Mat(n, n, [weights[i] if i == j else 0 for i in range(n) for j in range(n)])


class SixNodes(SizePath):
    def __init__(self, slot, spectator):
        super().__init__(slot, spectator, nodes=node_set("cheb6"))
        self.g0.append(embed(readout(6), slot))
        self.g1.append(readout(7))
        self.dg = [end-start for start,end in zip(self.g0,self.g1)]

    def data(self, t, y):
        mass, *coefficients = y.entries()
        if not mass_threshold(7) < mass < 6:
            raise ValueError("Mass outside positive-gap test interval")
        tr7, d7, scale = carrier(7, mass)
        tr6, d6, _ = carrier(6, mass)
        embedded, ed = embed(tr6,self.slot), embed(d6,self.slot)
        tr = ((1-t)*embedded+t*tr7).mid()
        derivative = ((1-t)*ed+t*d7).mid()
        gens = [start + t*step for start,step in zip(self.g0,self.dg)]
        m = (1-t)*self.spectator
        for control, generator in zip(coefficients,gens):
            m += control*generator
        return m.mid(), tr, derivative, gens, scale, embedded, tr7, coefficients


def probe(source, slots, spectators, steps):
    mass = A(source["mass"])
    scale = carrier(6,mass)[2]
    y = column([mass,*[A(a)/scale for a in real_coordinates(source)]])
    attempts=[]
    for slot,spectator in zip(slots,spectators,strict=True):
        path = SixNodes(slot,spectator)
        t, end, report = path.follow(y, step=.04, min_step=1e-7, max_steps=steps)
        row = dict(slot=slot, spectator=spectator, terminal_t=t, stopping=report,
                   endpoint_fitted_coordinates=[number(v,30) for v in end.entries()],
                   physical_seven_bit=t==1.)
        if t == 1.:
            row["literal_endpoint"] = path.diagnostics(A(1),end)
        attempts.append(row)
        print(slot,spectator,round(t,10),report,flush=True)
    return attempts


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("--slots",type=int,nargs="+",default=[0,3,6])
    parser.add_argument("--spectators",nargs="+",default=["1","1","-1"])
    parser.add_argument("--steps",type=int,default=48)
    parser.add_argument("--bits",type=int,default=352)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    ctx.prec=args.bits
    report=dict(bits=ctx.prec,max_steps=args.steps,source=args.input.name,
                attempts=probe(json.loads(args.input.read_text()),args.slots,args.spectators,args.steps))
    args.output.write_text(json.dumps(report,indent=2)+"\n")
