"""Choose one physical imaginary exchange using its Fermi-angle derivative."""

import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import sys

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "d7_seven_bit_retuning_20261203" / "certificate"))
from certify import chart, determinant_polynomial, literal, lower_decimal, matrix_at, physical_matrices, real_roots
from fit6 import node_set, real_coordinates, NodeFit


def matrices(point):
    m, t = physical_matrices(point)
    n = point["n"]
    w = [2*((i+1)*arb.pi()/(n+2)).sin()**2/(n+2) for i in range(n+1)]
    left, right = acb_mat(n,n), acb_mat(n,n)
    for i in range(n):
        m[i,i] += literal(point["zeta"])*w[i]
        if i < n-1:
            left[i,i+1] = acb(0,sum(w[i+2:]))
            right[i,i+1] = acb(0,sum(w[:i+1]))
            left[i+1,i] = -left[i,i+1]
            right[i+1,i] = -right[i,i+1]
    return m, t, left, right


def root_data(m, t, root_bits=84):
    _, phase, pencil, zero, infinity = chart(m, t)
    p = determinant_polynomial(pencil, zero, infinity)
    roots, _ = real_roots(p, root_bits)
    dp = p.derivative()
    phases, velocities = [], []
    for q in roots:
        z = phase*acb(1-q*q,2*q)/(1+q*q)
        cofactor = (-1)**(m.nrows()-1)*matrix_at(pencil,q).charpoly()[1].real
        velocities.append(dp(q)/(2*cofactor))
        phases.append(z)
    products = [a*b for a,b in combinations_with_replacement(phases,2)]
    def chord(xs):
        return min((abs(a-b).lower() for a,b in combinations(xs,2)), default=arb(0))
    return dict(roots=len(roots), pair_chord=lower_decimal(chord(products)),
                root_chord=lower_decimal(chord(phases)),
                min_cell_speed=lower_decimal(min((abs(v).lower() for v in velocities), default=arb(0))))


def response_scales(point, nodes):
    m, t, left, right = matrices(point)
    delta = arb("1e-34")
    rotation = acb(0,delta).exp()
    derivatives = [[], []]
    for x in nodes:
        z = acb(x,(1-x*x).sqrt())
        def bloch(phase):
            return m + phase*t + phase.conjugate()*t.transpose()
        h = bloch(z)
        dk = ((bloch(z*rotation).det()-bloch(z*rotation.conjugate()).det())/(2*delta)).real
        for values, g in zip(derivatives,[left,right]):
            dphase = ((h+delta*g).det()-(h-delta*g).det()).real/(2*delta)
            values.append(abs(float(dphase/dk)))
    return [1/max(values) for values in derivatives]


def nominate(point, mesh, fractions=(.035,.09,.16,.23)):
    nodes = node_set(mesh)
    if mesh != "cheb6":
        point = NodeFit(nodes).solve(point["mass"],real_coordinates(point))["input"]
    lengths = response_scales(point,nodes)
    m, t, left, right = matrices(point)
    trials = []
    for key, g, length in zip(("kappaL","kappaR"),(left,right),lengths):
        for fraction in fractions:
            strength = format(fraction*length,".2g")
            values = root_data(m+literal(strength)*g,t)
            trials.append(dict(swap=key, imaginary=strength, **values))
    accepted = [a for a in trials if a["roots"]==12 and float(a["pair_chord"]) > 0]
    if not accepted:
        return dict(trials=trials, input=None)
    best = max(accepted,key=lambda a:float(a["pair_chord"]))
    chosen = dict(point)
    chosen[best["swap"]] = [point[best["swap"]][0],best["imaginary"]]
    return dict(mesh=mesh, response_lengths=lengths, trials=trials, best=best, input=chosen)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("--mesh",choices=("cheb6","generic"), default="cheb6")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    ctx.prec=512
    report=nominate(json.loads(args.input.read_text()),args.mesh)
    args.output.write_text(json.dumps(report,indent=2)+"\n")
    print(report.get("best"))
