"""Move the five reciprocal cosines and split them on one physical swap axis.

All solving, Cayley interpolation and final sign tests use Decimal at 76
digits. A binary64 polynomial root solve supplies starting guesses only.
The separate auditor encloses the cubic clock and interval coefficients.
"""

import argparse
from decimal import Decimal as D
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import time

import numpy as np

from follow import Model, N, ONE, ZERO, dec, solve_decimal
from algebraic_n5 import cubic_clock
from certify import lagrange_basis
from physical import carrier_hopping, clock_controls

HERE = Path(__file__).resolve().parent
TARGETS = [
    [".951", ".590", ".023", "-.558", "-.941"],
    [".957", ".620", "-.013", "-.578", "-.955"],
    [".941", ".533", ".073", "-.477", "-.904"],
    [".914", ".467", "-.061", "-.581", "-.957"],
]


def desired(cosines, lead):
    # det = det(T) product [(z+1/z)-2*x_j], z=exp(ik).
    f = {0:lead}
    for root in cosines:
        out = {}
        for q, h in f.items():
            for key, value in ((q-1,h),(q+1,h),(q,-2*root*h)):
                out[key] = out.get(key,ZERO)+value
        f = out
    assert f[5] == lead and all(f[-q] == f[q] for q in range(5))
    return [f[q]-int(q == 3)*lead for q in range(5)]


def fit_cosines(model, start, target):
    x = [D(str(v))/model.scale for v in start]
    goal = desired(list(map(D,target)),model.lead)
    for iteration in range(10):
        f, jac = model.hp(x)
        change = solve_decimal(jac, [y-c for y,c in zip(goal,f)])
        x = [a+b for a,b in zip(x,change)]
        if max(map(abs,change)) < D("1e-56"):
            break
    real = [format(a*model.scale,".57g") for a in x]
    f, _ = model.hp([D(a)/model.scale for a in real])
    error = max(abs((y-v)/model.lead) for y,v in zip(goal,f))
    if error > D("1e-36"):
        raise ArithmeticError("five-cosine target did not polish")
    return real, str(error), iteration+1


def det(matrix):
    size = len(matrix)
    current = {0:(ONE,ZERO)}
    for row in matrix:
        following = {}
        for mask,(r,i) in current.items():
            for j,(a,b) in enumerate(row):
                if mask >> j & 1:
                    continue
                key = mask | 1 << j
                sign = (-1)**((mask >> (j+1)).bit_count())
                ar,ai = following.get(key,(ZERO,ZERO))
                following[key] = (ar+sign*(r*a-i*b),ai+sign*(r*b+i*a))
        current = following
    re,im = current[(1<<size)-1]
    if abs(im) > D("1e-61")*(1+abs(re)):
        raise ArithmeticError("Hermiticity lost in Cayley determinant")
    return re


@lru_cache(None)
def interpolation(n):
    basis = lagrange_basis(list(range(-n,n+1)))
    return [[dec(a) for a in row] for row in basis]


def polynomial(values,n):
    basis = interpolation(n)
    return [sum(v*row[j] for v,row in zip(values,basis)) for j in range(2*n+1)]


def at(poly,t):
    value = ZERO
    for c in reversed(poly):
        value = value*t+c
    return value


class CayleySymbol:
    def __init__(self,mass,real):
        self.t = [[dec(v) for v in row] for row in carrier_hopping(5,Q(mass))]
        weights,_,_ = cubic_clock(280)
        p,ll,rr = clock_controls(weights)
        self.profiles = [list(map(dec,ll)),list(map(dec,rr))]
        mu,eta,kl,kr,zeta = map(D,real)
        self.m = [[ZERO for _ in range(N)] for _ in range(N)]
        for i in range(N):
            self.m[i][i] = mu+eta*dec(p[i])+zeta*dec(weights[i])
            if i+1<N:
                self.m[i][i+1] = self.m[i+1][i] = kl*dec(ll[i])+kr*dec(rr[i])

    def matrix(self,q,axis,amplitude):
        result = []
        for i in range(N):
            row = []
            for j in range(N):
                re = (1+q*q)*self.m[i][j]+(1-q*q)*(self.t[i][j]+self.t[j][i])
                im = 2*q*(self.t[i][j]-self.t[j][i])
                if abs(i-j) == 1:
                    im += (j-i)*(1+q*q)*amplitude*self.profiles[axis][min(i,j)]
                row.append((re,im))
            result.append(row)
        return result

    def assess(self,axis,amplitude):
        grid = [self.matrix(q,axis,amplitude) for q in range(-5,6)]
        poly = polynomial([det(m) for m in grid],5)
        der = [i*v for i,v in enumerate(poly) if i]
        norm = max(map(abs,poly))
        if abs(poly[-1]) < norm*D("1e-34"):
            return None
        guesses = np.roots([float(v/norm) for v in reversed(poly)])
        if max(abs(v.imag)/(1+abs(v.real)) for v in guesses) > 1e-8:
            return None
        roots = []
        for value in sorted(v.real for v in guesses):
            t = D(str(value))
            for _ in range(12):
                correction = at(poly,t)/at(der,t)
                t -= correction
                if abs(correction) < D("1e-55")*(1+abs(t)):
                    break
            width = D("1e-28")*(1+abs(t))
            if at(poly,t-width)*at(poly,t+width) >= 0:
                return None
            if roots and t-roots[-1] <= 3*width:
                return None
            roots.append(t)
        # At a simple zero in the orthonormal code E'(k)=P'(t)/(2 C(t)).
        cof_values = []
        for m in grid[1:-1]:
            cof_values.append(sum(det([[v for j,v in enumerate(row) if j != a]
                                       for i,row in enumerate(m) if i != a]) for a in range(N)))
        cof = polynomial(cof_values,4)
        speeds = [at(der,t)/(2*at(cof,t)) for t in roots]
        points = [complex(float((1-t*t)/(1+t*t)),float(2*t/(1+t*t))) for t in roots]
        products = [z*w for i,z in enumerate(points) for w in points[i:]]
        pair = min(abs(a-b) for a,b in combinations(products,2))
        return dict(tan_half_roots=[format(t,".32g") for t in roots],
                    slopes_tau=[format(s,".27g") for s in speeds],
                    min_abs_slope=float(min(map(abs,speeds))), pair_chord=pair,
                    root_chord=min(abs(a-b) for a,b in combinations(points,2)),
                    bracket_relative_halfwidth="1e-28",
                    angles=[float(np.angle(z)) for z in points])


def physical_input(mass,real,axis,amplitude):
    return dict(n=5,mass=mass,mu=real[0],eta=real[1],kappaL=[real[2],str(amplitude if axis==0 else ZERO)],
                kappaR=[real[3],str(amplitude if axis==1 else ZERO)],zeta=real[4])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode",required=True,choices=["smoke","production"])
    parser.add_argument("--output",type=Path,required=True)
    options = parser.parse_args()
    pilots = options.mode == "smoke"
    seeds = json.loads((HERE/"refine_seeds.json").read_text())["seeds"][:1 if pilots else 2]
    magnitudes = ["0.5e-12","1.6e-12","3e-12"] if pilots else [
        "0.16e-12","0.32e-12","0.6e-12","1e-12","1.6e-12",
        "2.4e-12","3.6e-12","5.4e-12","8.1e-12","13e-12"]
    start = time.monotonic()
    report=dict(mode=options.mode, precision_digits=76, real_target_order="cosines",
                all_real_controls_in_tau=True, attempts=0, accepted=0, targets=[])
    accepted=[]
    for seed in seeds:
        mass=seed["mass"]
        model=Model(mass)
        for target in TARGETS[:1 if pilots else 4]:
            real,error,iters=fit_cosines(model,seed["real"],target)
            sym=CayleySymbol(mass,real)
            record=dict(seed=seed["label"],cosines=target,real_control_strings=real,
                        harmonic_target_residual_F5=error,newton_steps=iters,successful_trials=[])
            for axis in (range(1) if pilots else range(2)):
                for value in magnitudes:
                    amplitude=D(value)
                    report["attempts"]+=1
                    obs=sym.assess(axis,amplitude)
                    if obs is None:
                        continue
                    report["accepted"]+=1
                    data=physical_input(mass,real,axis,amplitude)
                    candidate=dict(physical=data,seed=seed["label"],cosines=target,**obs)
                    accepted.append(candidate)
                    record["successful_trials"].append(dict(axis=axis,amplitude=value,
                        pair_chord=obs["pair_chord"],min_abs_slope=obs["min_abs_slope"]))
            report["targets"].append(record)
            # The first candidate had chord .0002662 and vmin 7.67e-13.
            # Keep unrounded tradeoffs and nominate a candidate increasing both.
            if accepted:
                frontier=[a for a in accepted if not any(
                    b["pair_chord"]>a["pair_chord"] and b["min_abs_slope"]>a["min_abs_slope"]
                    for b in accepted)]
                report["pareto"]=sorted(frontier,key=lambda a:-a["pair_chord"])
                above=[a for a in accepted if a["min_abs_slope"]>=7.67252e-13]
                report["nominee"]=max(above or accepted,key=lambda a:a["pair_chord"])
            report["elapsed_seconds"]=time.monotonic()-start
            options.output.write_text(json.dumps(report,indent=2)+"\n")
            print(seed["label"],target, len(record["successful_trials"]),flush=True)


if __name__=="__main__":
    main()
