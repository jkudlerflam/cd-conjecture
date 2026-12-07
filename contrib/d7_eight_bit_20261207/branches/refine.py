"""Refit reciprocal eight-bit inputs using the physical pair grid at each Newton step."""
import argparse
import json
from math import comb
from pathlib import Path
import sys
import time

from flint import arb as A, arb_mat as Mat, arb_poly, ctx

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "d7_seven_bit_retuning_20261203" / "inverse"
sys.path.insert(0, str(OLD))
from size_continuation import carrier, cheb_nodes, clock, column, dots, mass_threshold


def num(x, digits=52):
    return x.mid().str(digits, radius=False)


class PhysicalFit:
    def __init__(self, nodes=None, fixed_mass=None, fifth_harmonic=False):
        self.n = 8
        self.fixed = fixed_mass
        self.nodes = cheb_nodes(5) if nodes is None else [A(str(x)) for x in nodes]
        if len(self.nodes)+int(fifth_harmonic) != (5 if self.fixed is None else 4):
            raise ValueError("require one target per free physical parameter")
        self.clock = clock(self.n)
        self.threshold = mass_threshold(self.n)
        self.zs = list(map(A, ("-4","-2","-1.5","-1","1","1.25","1.5","2","4")))
        xs = [(z + 1/z)/2 for z in self.zs]
        self.vinverse = Mat([[x**j for j in range(9)] for x in xs]).inv().mid()
        rows = [[x**j for j in range(9)] for x in self.nodes]
        if fifth_harmonic:
            # The z^5 coefficient of ((z+1/z)/2)^j.
            rows.append([A(comb(j,(j-5)//2))/2**j if j>=5 and j%2 else A(0)
                         for j in range(9)])
        self.evaluate = (Mat(rows)*self.vinverse).mid()
        self.fixed_transfer = carrier(8, fixed_mass) if fixed_mass is not None else None

    def model(self, u):
        gap = (u[0,0]).exp() if self.fixed is None else self.fixed-self.threshold
        if not A("1e-16") < gap < 20:
            raise ValueError("mass gap outside fit domain")
        mass = self.threshold + gap if self.fixed is None else self.fixed
        t, dt, scale = self.fixed_transfer or carrier(8, mass)
        values = u.entries()[-4:]
        onsite = self.clock[0]*values[0]
        for v,g in zip(values[1:], self.clock[1:]):
            onsite += v*g
        return mass, scale, onsite.mid(), t, (dt*gap).mid()

    def sample(self, u):
        mass, scale, onsite, t, dt = self.model(u)
        vals, jac = [], []
        for z in self.zs:
            h = onsite+z*t+t.transpose()/z
            directions = ([z*dt+dt.transpose()/z] if self.fixed is None else []) + self.clock
            d, gradient = dots(h,directions)
            vals.append(d)
            jac.append(gradient)
        return ((self.evaluate*column(vals)).mid(), (self.evaluate*Mat(jac)).mid(),
                (self.vinverse*column(vals)).mid(), mass, scale)

    def solve(self, mass, controls, max_steps=24):
        m = A(str(mass)) if self.fixed is None else self.fixed
        scale = (self.fixed_transfer or carrier(8,m))[2]
        coords = [A(str(v))/scale for v in controls]
        if self.fixed is None:
            coords = [(m-self.threshold).log()] + coords
        u = column(coords)
        errors = []
        for iteration in range(max_steps):
            f, jac, poly, m, scale = self.sample(u)
            correction = jac.solve(-f).mid()
            max_error = max(abs(float(v)) for v in correction.entries())
            if not max_error < 100:
                raise ValueError("Newton step exceeds trusted scale")
            errors.append(max_error)
            if max_error < 1e-42:
                break
            # Cap one update in this gap/normalized-control chart. Close to
            # a fit we always take the full Newton correction.
            step = min(1, 1.2/max_error)
            u = (u+correction*A(step)).mid()
        else:
            raise ValueError("no local Newton convergence")
        c = u.entries()[-4:]
        quotient = poly.entries()
        remainders = []
        for x in self.nodes:
            for j in range(len(quotient)-2,-1,-1):
                quotient[j] += x*quotient[j+1]
            remainders.append(quotient.pop(0))
        # Approximate quotient roots are diagnostic of the prescribed-root
        # manifold. The chiral input is checked independently after rounding.
        residual = arb_poly(quotient)
        roots = residual.complex_roots(tol=1e-35)
        result = {"mass": num(m), "controls": [num(v*scale) for v in c],
                  "target_cosines": [num(x) for x in self.nodes],
                  "scale_minus_T_last_first": num(scale), "newton_steps": len(errors),
                  "last_step_inf_norm": errors[-1],
                  "max_division_remainder_relative_to_quotient": max(
                      abs(float(v)) for v in remainders)/max(abs(float(v)) for v in quotient),
                  "quotient_coefficients_low_to_high": [num(v) for v in quotient],
                  "remaining_cosine_roots": [[num(v.real,33),"0" if v.imag.contains(0)
                                               else num(v.imag,33)] for v in roots],
                  "mass_gap": num(m-self.threshold)}
        return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--nodes",nargs="+")
    p.add_argument("--fixed-mass")
    p.add_argument("--target",choices=("five","t4-center","t4-f5"),default="five")
    p.add_argument("--bits",type=int,default=384)
    args=p.parse_args()
    ctx.prec=args.bits
    nodes=args.nodes
    if args.target.startswith("t4"):
        nodes=[num(x,64) for x in cheb_nodes(4)]+(["0"] if args.target=="t4-center" else [])
    model=PhysicalFit(nodes, A(args.fixed_mass) if args.fixed_mass else None,
                      fifth_harmonic=args.target=="t4-f5")
    payload=json.loads(args.input.read_text())
    seeds=payload["seeds"] if isinstance(payload,dict) else payload
    seeds=[s for s in seeds if s.get("target",args.target)==args.target]
    report={"working_bits":args.bits,"target":args.target,"seeds":len(seeds),"refined":[],"rejected":[]}
    t0=time.monotonic()
    for index, seed in enumerate(seeds):
        try:
            row=model.solve(seed["mass"], seed["controls"])
        except (ValueError, ZeroDivisionError, ArithmeticError) as exc:
            report["rejected"].append({"index":index,"error":str(exc)})
            continue
        existing=next((r for r in report["refined"] if
                       abs(float(row["mass"])-float(r["mass"])) < 1e-10 and
                       max(abs(float(v)-float(w)) for v,w in zip(row["controls"],r["controls"]))<1e-9),
                      None)
        if existing is None:
            row["source_indices"]=[index]
            report["refined"].append(row)
            print(f"{index}: mass {row['mass'][:18]}, remaining cosines "
                  f"{[(a[:12],b[:10]) for a,b in row['remaining_cosine_roots']]}",flush=True)
        else:
            existing["source_indices"].append(index)
    report["elapsed_seconds"]=time.monotonic()-t0
    args.output.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
