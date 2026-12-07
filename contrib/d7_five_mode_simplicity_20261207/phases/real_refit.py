"""Alternate determinant signs while increasing one or both physical phases.

At the published mass the four real weak coordinates control the four
lowest cosine harmonics locally. Search in those better-conditioned
coordinates, then Newton-refit and round physical decimal inputs, which
are checked separately with the existing interval verifier.
"""
import argparse
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx
import numpy as np
from scipy.optimize import minimize

from phase_plane import center
from certify import certify, literal, physical_matrices, real_value


class Symbol:
    def __init__(self, data):
        self.data = data
        self.base = [literal(data["mu"]),literal(data["eta"]),
                     literal(data["kappaL"][0]),literal(data["kappaR"][0]),arb(0),arb(0)]
        n = data["n"]
        zero_data = {**data,"mu":"0","eta":"0","kappaL":["0","0"],"kappaR":["0","0"]}
        zero, t = physical_matrices(zero_data)
        self.basis = []
        for i in range(6):
            v = [str(int(i == j)) for j in range(6)]
            self.basis.append(physical_matrices({**zero_data,"mu":v[0],"eta":v[1],
                            "kappaL":[v[2],v[4]],"kappaR":[v[3],v[5]]})[0])
        self.zero = zero
        z = acb((2*arb.pi()/15).cos(),(2*arb.pi()/15).sin())
        self.hops = [z**k*t + z.conjugate()**k*t.transpose() for k in range(15)]
        self.dft = acb_mat([[z.conjugate()**(k*j)/15 for k in range(15)]
                            for j in range(n+1)])

    def evaluate(self,x,derivative=True):
        onsite = sum((a*b for a,b in zip(x,self.basis)),self.zero)
        values = []
        for t in self.hops:
            h = t+onsite
            det = real_value(h.det())
            row = [det]
            if derivative:
                adj = det*h.inv()
                row += [real_value((adj*mat).trace()) for mat in self.basis]
            values.append(row)
        return self.dft*acb_mat(values)

    def linearized(self):
        f = self.evaluate(self.base)
        scale = f[5,0].real
        response = np.array([[complex(f[i,j]/scale) for j in range(7)] for i in range(8)])
        real_inverse = np.linalg.inv(response[:4,1:5].real)
        axes = np.column_stack((response[:,1:5]@real_inverse,
                                response[:,5:]*1e-9))
        return response[:,0],axes,scale

    def refit(self,objectives,left,right,scale):
        from flint import arb_mat
        x = list(self.base)
        x[4:] = [literal(left),literal(right)]
        wanted = [arb(str(a))*scale for a in objectives]
        for _ in range(12):
            result = self.evaluate(x)
            residual = arb_mat([[result[i,0].real-w] for i,w in enumerate(wanted)])
            jac = arb_mat([[result[i,j].real for j in range(1,5)] for i in range(4)])
            step = jac.solve(residual)
            x[:4] = [(v-step[i,0]).mid() for i,v in enumerate(x[:4])]
            if max(abs(v).upper() for v in step.entries()) < arb("1e-32"):
                break
        else:
            raise ArithmeticError("physical Newton refit failed")
        return x


def improve(f0, directions, choice, margin, initial=None):
    j = np.arange(8)
    # The choice fixes the inactive axis or gives both axes a shared
    # scale. For "both", the negative RR phase is independently fitted.
    if choice == "R":
        axes = np.column_stack((directions[:,:4], directions[:,5]))
    elif choice == "L":
        axes = np.column_stack((directions[:,:4], directions[:,4]))
    elif choice == "both":
        axes = np.column_stack((directions[:,:4], directions[:,4],directions[:,5]))
    else:
        axes = np.column_stack((directions[:,:4],directions[:,4]+float(choice)*directions[:,5]))
    ncontrols = axes.shape[1]
    baseline = np.arange(10)*np.pi/5
    start = np.r_[np.zeros(ncontrols),baseline] if initial is None else initial
    parity = (-1.)**np.arange(10)
    multiplicity = np.r_[1,2*np.ones(7)]

    def signs(x,derivative):
        controls,k = x[:ncontrols],x[ncontrols:]
        f = f0+axes@controls
        v = multiplicity*np.exp(1j*k[:,None]*j)
        if derivative:
            return parity[:,None]*np.column_stack(((v@axes).real,
                         np.diag((v@(1j*j*f)).real)))
        return parity*(v@f).real-margin

    spacing = np.zeros((10,ncontrols+10))
    for i in range(10):
        spacing[i,ncontrols+i] = -1
        spacing[i,ncontrols+(i+1)%10] = 1
    shift = np.r_[np.zeros(9),2*np.pi]-.025
    constraints = [dict(type="ineq",fun=lambda x: signs(x,False),
                        jac=lambda x: signs(x,True)),
                   dict(type="ineq",fun=lambda x: spacing@x+shift,jac=lambda x:spacing)]
    if choice == "both":
        relative = np.zeros(ncontrols+10)
        relative[4:6] = -1
        constraints.append(dict(type="ineq",fun=lambda x:relative@x,jac=lambda x:relative))
    slope = np.zeros(ncontrols+10)
    slope[4] = -1
    fit = minimize(lambda x:slope@x,start,jac=lambda x:slope,method="SLSQP",
                   constraints=constraints, bounds=[(-300,300)]*4+
                   [(0,250)]+([(-1200,0)] if choice=="both" else [])+
                   [(v-1.2,v+1.2) for v in baseline],
                   options={"ftol":1e-11,"maxiter":320})
    return fit, axes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--choices",nargs="+",default=["R","both"])
    parser.add_argument("--margins",type=float,nargs="+",default=[.5,.15])
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    ctx.prec = 384
    model = Symbol(center())
    f0, directions, scale = model.linearized()
    results = []
    for choice in args.choices:
        for margin in args.margins:
            fit, axes = improve(f0,directions,choice,margin)
            strength = fit.x[4]
            if choice == "L":
                l,r = strength,0.
            elif choice == "R":
                l,r = 0.,strength
            elif choice == "both":
                l,r = strength,fit.x[5]
            else:
                l,r = strength,float(choice)*strength
            left, right = (format(v*1e-9,".5g") for v in (l,r))
            targets = (f0 + axes@fit.x[:axes.shape[1]])[:4].real
            u,e,a,b,_,_ = model.refit(targets,left,right,scale)
            data = {**model.data,"mu":format(float(u),".13g"),"eta":format(float(e),".13g"),
                    "kappaL":[format(float(a),".13g"),left],
                    "kappaR":[format(float(b),".13g"),right]}
            check = certify(data,96)
            results.append(dict(choice=choice,margin=margin,slsqp_status=fit.message,
              fitted_angles=fit.x[axes.shape[1]:].tolist(),data=data,
              count=check["real_fermi_points"],slope=check["minimum_abs_cell_velocity_lower_bound"],
              chord=check["minimum_pair_sum_chord_lower_bound"]))
    args.output.write_text(json.dumps(results,indent=2)+"\n")
    for row in results:
        print(row["choice"],row["margin"],row["data"]["kappaL"][1],
              row["data"]["kappaR"][1],row["count"],row["slope"],row["chord"])


if __name__ == "__main__":
    main()
