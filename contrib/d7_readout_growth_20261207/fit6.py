"""Polish six reciprocal zeros in the literal WR1 controls and the carrier mass.

The determinant at real z outside the circle is a polynomial of degree six
in (z+1/z)/2. Off-circle interpolation evaluates its physical node values
and all analytic first derivatives without inverting a singular Fermi matrix.
Midpoints are taken between Newton steps. A separate interval audit applies
to the final, rounded literal input.
"""

import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys

from flint import arb as A, arb_mat as Mat, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "d7_seven_bit_retuning_20261203" / "inverse"))
from size_continuation import carrier, clock, column, dots, mass_threshold


def number(x, digits=56):
    return x.mid().str(digits, radius=False)


def input_tuple(mass, physical):
    mu, eta, left, right, readout = map(number, physical)
    return dict(n=6, mass=number(mass), mu=mu, eta=eta, kappaL=[left, "0"],
                kappaR=[right, "0"], zeta=readout)


def real_coordinates(source):
    return [source["mu"], source["eta"], source["kappaL"][0], source["kappaR"][0], source["zeta"]]


@lru_cache(None)
def generators():
    weights = [((A.pi()*(i+1)/8).sin())**2/4 for i in range(7)]
    wr1 = Mat(6, 6, [weights[i] if i == j else 0 for i in range(6) for j in range(6)])
    return [*clock(6), wr1]


def node_set(name):
    if name == "cheb6":
        shifts = [A(".5")]*6
    elif name == "generic":
        shifts = list(map(A, [".36", ".55", ".47", ".65", ".31", ".61"]))
    else:
        raise ValueError(name)
    return [(A.pi()*(j+shift)/6).cos() for j, shift in enumerate(shifts)]


class NodeFit:
    def __init__(self, nodes):
        self.nodes = nodes
        self.z = list(map(A, ["-4", "-2.4", "-1.3", "1.3", "1.8", "2.8", "4.7"]))
        x = [(z+1/z)/2 for z in self.z]
        vand = Mat([[v**j for j in range(7)] for v in x])
        self.evaluate = Mat([[v**j for j in range(7)] for v in nodes]) * vand.inv()
        self.basis = generators()

    def sample(self, coordinates):
        mass, *controls = coordinates.entries()
        if not mass_threshold(6) < mass < 8:
            raise ValueError("Mass outside the scanned positive-gap range")
        tr, dm, scale = carrier(6, mass)
        m = Mat(6, 6)
        for coefficient, generator in zip(controls, self.basis):
            m += coefficient * generator
        values, jac = [], []
        for z in self.z:
            h = m + z*tr + tr.transpose()/z
            value, gradient = dots(h, [z*dm + dm.transpose()/z, *self.basis])
            values.append(value)
            jac.append(gradient)
        return (self.evaluate*column(values)).mid(), (self.evaluate*Mat(jac)).mid(), tr.det(), scale

    def solve(self, mass, physical):
        mass = A(str(mass))
        scale = carrier(6, mass)[2]
        coords = column([mass, *[A(str(x))/scale for x in physical]])
        history = []
        for _ in range(36):
            f, jac, lead, scale = self.sample(coords)
            ratio = max(abs(float(x/lead)) for x in f.entries())
            step = jac.solve(-f).mid()
            length = max(abs(float(x)) for x in step.entries())
            history.append(dict(mass=number(coords[0, 0], 18), residual_in_det_T_units=ratio,
                                max_normalized_update=length))
            if ratio < 1e-32 and length < 1e-30:
                break
            if length > 25 or not all(x.is_finite() for x in step.entries()):
                raise ValueError(f"Newton correction escaped the local branch, size {length:.3g}")
            coords = (coords + step).mid()
        else:
            raise ValueError(f"Newton iteration limit, residual/F6={ratio:.3g}")
        mass, *x = coords.entries()
        return dict(input=input_tuple(mass, [v*scale for v in x]), iteration=history,
                    prescribed_cosines=[number(x) for x in self.nodes])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--nodes", choices=["cheb6", "generic"], default="cheb6")
    parser.add_argument("--bits", type=int, default=448)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    ctx.prec = args.bits
    point = json.loads(args.input.read_text())
    result = NodeFit(node_set(args.nodes)).solve(point["mass"], real_coordinates(point))
    result.update(bits=ctx.prec, mesh=args.nodes)
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(result["input"], result["iteration"][-1])


if __name__ == "__main__":
    main()
