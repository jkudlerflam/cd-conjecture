"""Differentiate the n=6 five-node continuation at the two original anchors.

All mass derivatives include differentiating the three charged-grid
resolvents. The frozen numerical scale only conditions the linear systems.
The symmetric displaced solves check the analytic tangent in physical units.
"""

import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path

from fixed_mass import FixedMass, dot, inverse_det


HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / 'd7_larger_n_20261129'


def constraints(g):
    if isinstance(g[0], list):
        return g[:4]+[[a-b for a,b in zip(g[4],g[6])]]
    return g[:4]+[g[4]-g[6]]


def solve(mass, physical):
    m = FixedMass(mass)
    q = [v/m.scale for v in physical]
    for _ in range(12):
        f, g = m.equations(q, with_mass=True)
        f5, j = constraints(f), constraints(g)
        correction = [dot(row, f5) for row in inverse_det([r[1:] for r in j])[0]]
        if max(map(abs,correction)) < D('1e-55'):
            break
        q = [v-dq for v,dq in zip(q,correction)]
    else:
        raise ArithmeticError('five-node solve did not close')
    assert max(abs(v/m.lead) for v in f5) < D('1e-34')
    jac = [r[1:] for r in j]
    rhs = [-r[0] for r in j]
    tangent = [dot(row,rhs) for row in inverse_det(jac)[0]]
    # Tr(T^-1 M)=F5/F6, sum of the five prescribed T5 nodes vanishes.
    root = -f[5]/(2*f[6])
    total = lambda row: row[0]+dot(row[1:], tangent)
    derivative = -(total(g[5])+2*root*total(g[6]))/(2*f[6])
    return root, derivative, [v*m.scale for v in tangent], [v*m.scale for v in q]


def run():
    low = json.loads((OLD/'inverse_search/refined6.json').read_text())['input']
    hi = json.loads((OLD/'continuation/high_mass6.json').read_text())['real_controls_and_mass']
    anchors = [[low['mass'],low['mu'],low['eta'],low['kappaL'][0],low['kappaR'][0]], hi]
    rows = []
    for item in anchors:
        mass,*q = map(D,item)
        q.append(D(0))
        root, slope, tangent, q0 = solve(mass,q)
        step = D('1e-9')
        xn = []
        for h in (-step,step):
            guess = [v+h*d for v,d in zip(q0,tangent)]
            xn.append(solve(mass+h,guess)[0])
        difference = (xn[1]-xn[0])/(2*step)
        assert abs(slope-difference) < D('1e-10')*abs(slope)
        rows.append(dict(mass=str(mass), x6=str(root), x6_per_mass=str(slope),
                         local_mass_shift_for_x6_zero=str(-root/slope),
                         physical_control_order=['mu','eta','Re kappaL','Re kappaR','zeta'],
                         dphysical_per_mass=[str(v) for v in tangent],
                         central_difference_step=str(step), central_difference=str(difference),
                         max_anchor_shift=str(max(abs(a-b) for a,b in zip(q,q0)))))
    return dict(scope='Local five-T5-node derivative on reciprocal one-projector controls. '
                      'A linear extrapolation in a is not a branch bracket.', rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec=90
        report=run()
    args.output.write_text(json.dumps(report,indent=1)+'\n')
