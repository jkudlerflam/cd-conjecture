"""Follow physical WR1 five-node branches of the seven-bit reciprocal symbol.

The Newton unknowns are log(a-a_threshold) and five dimensionless controls
in units of -T[6,0]. Only the output physical coefficients multiply tau.
This search discards Arb radii between steps. It is a numerical branch search;
a physical endpoint has to pass a separate outward-rounded point certificate.
"""
import argparse
import json
import math
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from flint import arb as A, arb_mat as Mat, ctx

HERE = Path(__file__).resolve().parent
SEVEN = HERE.parents[1] / 'd7_seven_bit_retuning_20261203'
sys.path.insert(0, str(SEVEN / 'inverse'))
from size_continuation import carrier, clock, column, mass_threshold, numeral

N = 7


def cheb(x, degree):
    vals = [A(1), x]
    for _ in range(2, degree+1):
        vals.append(2*x*vals[-1] - vals[-2])
    return vals


def derivative_rows(h, generators):
    det = h.det()
    adj = (det*h.inv()).mid()
    return det, [(adj*g).trace() for g in generators]


def norm(y):
    return math.sqrt(sum(float(x)**2 for x in y.entries()))


def as_array(m):
    return np.array([float(x.mid()) for x in m.entries()]).reshape(m.nrows(), m.ncols())


class BranchPath:
    def __init__(self):
        self.threshold = mass_threshold(N)
        weights = [2*((A.pi()*(i+1)/(N+2)).sin())**2/(N+2) for i in range(N)]
        wr1 = Mat(N, N, [weights[i] if i == j else 0
                          for i in range(N) for j in range(N)])
        self.gens = clock(N) + [wr1]
        self.mesh = list(map(A, ['-4', '-2', '-1.5', '-1', '1', '1.5', '2', '4']))
        vand = []
        for z in self.mesh:
            cs = cheb((z+1/z)/2, N)
            vand.append([cs[0], *[2*x for x in cs[1:]]])
        self.inverse = Mat(vand).inv().mid()
        # F0=F1=F2=0, F3-F7=F4-F6=0, precisely T5 divides D.
        rows = [[int(i == j) for j in range(8)] for i in range(5)]
        rows[3][7] = rows[4][6] = -1
        self.constraint = (Mat(rows)*self.inverse).mid()

    def start(self, data):
        mass = A(str(data['mass']))
        scale = carrier(N, mass)[2]
        co=[A(v)/scale for v in data['real_controls']]
        if len(co)==4:
            co.append(A(0))
        assert len(co)==5
        return column([(mass-self.threshold).log(), *co])

    def evaluate(self, y):
        values = y.entries()
        gap = values[0].exp()
        if not 1e-7 < float(gap) < 3 or max(abs(float(x)) for x in values[1:]) > 100:
            raise ValueError('left the search bounds')
        mass = self.threshold + gap
        t, dt, scale = carrier(N, mass)
        dt *= gap
        onsite = Mat(N, N)
        for weight, gen in zip(values[1:], self.gens):
            onsite += weight*gen
        vals, jac = [], []
        for z in self.mesh:
            h = onsite + z*t + t.transpose()/z
            dm = z*dt + dt.transpose()/z
            det, row = derivative_rows(h, [dm, *self.gens])
            vals.append(det)
            jac.append(row)
        parts = Mat([[v, *row] for v, row in zip(vals, jac)])
        all_harmonics = (self.inverse*parts).mid()
        required = (self.constraint*parts).mid()
        return mass, scale, all_harmonics, required

    def equations(self, y, normal=None, plane=None, target=None):
        mass, scale, harmonics, req = self.evaluate(y)
        rows = req.table()
        if normal is not None:
            displacement = y-plane
            rows.append([(normal.transpose()*displacement)[0, 0], *normal.entries()])
        if target is not None:
            x = target
            # At a T5 fit the quotient is 2G, where G=F5+2F6 x+2F7 T2(x).
            rows.append([harmonics[5,j] + 2*x*harmonics[6,j]
                         + 2*(2*x*x-1)*harmonics[7,j] for j in range(7)])
        vals = column([row[0] for row in rows])
        jac = Mat([row[1:] for row in rows])
        return vals, jac, (mass, scale, harmonics)

    def refine(self, y, *, normal=None, plane=None, target=None, cap=12):
        for iteration in range(cap):
            f, jac, last = self.equations(y, normal, plane, target)
            step = jac.solve(-f).mid()
            err = norm(step)
            if not math.isfinite(err) or err > 2.0:
                raise ValueError('large Newton correction')
            rows=6 if target is not None else 5
            if err < 1e-44 and max(abs(float(f[j,0]/last[2][7,0])) for j in range(rows))<1e-16:
                return y, last, iteration+1
            y = (y+step).mid()
        raise ValueError('Newton iteration limit')

    def frame(self, y):
        _, jac, info = self.equations(y)
        # The 5x6 real Jacobian gives the direction of the zero manifold.
        # Scaling each row keeps row size out of the tangent calculation.
        j = as_array(jac)
        j /= np.linalg.norm(j, axis=1)[:, None]
        _, singular, vh = np.linalg.svd(j, full_matrices=True)
        return column([A(float(a)) for a in vh[-1]]), singular[-1], info


def residual_g(harmonics, x):
    return harmonics[5,0] + 2*x*harmonics[6,0] + 2*(2*x*x-1)*harmonics[7,0]


def diagnostics(path, y, info):
    mass, scale, h = info
    a, b, c = 4*h[7,0], 2*h[6,0], h[5,0]-2*h[7,0]
    disc = b*b-4*a*c
    roots = []
    if disc > 0:
        large = -(b+(disc.sqrt() if b>=0 else -disc.sqrt()))/(2*a)
        roots = [numeral(r) for r in sorted((large, c/(a*large)), key=abs)]
    errors = [h[0,0],h[1,0],h[2,0],h[3,0]-h[7,0],h[4,0]-h[6,0]]
    return dict(mass=numeral(mass), real_controls=[numeral(v*scale) for v in y.entries()[1:]],
                quotient_root_cosines=roots,
                quotient_descending=[numeral(v) for v in (a,b,c)],
                maximum_factor_residual_over_F7=max(abs(float(v/h[7,0])) for v in errors))


def direct_six_nodes(path, seed, cap=32):
    """The six roots of T6 impose F0=...=F4=0 and F5=F7 on n=7."""
    y=path.start(seed)
    history=[]
    failure=None
    accepted=0
    def normalized(h):
        ratios=[h[q,0]/h[7,0] for q in range(6)]
        vals=column([v-int(q==5) for q,v in enumerate(ratios)])
        jac=Mat([[(h[q,j]-ratios[q]*h[7,j])/h[7,0] for j in range(1,7)]
                 for q in range(6)])
        return vals, jac
    for it in range(cap):
        try:
            mass,scale,h,_=path.evaluate(y)
            f,jac=normalized(h)
            err=max(abs(float(x)) for x in f.entries())
            step=jac.solve(-f).mid()
            delta=norm(step)
            rec=dict(iteration=it,mass=float(mass),zeta=float(y[5,0]*scale),
                     max_equation_residual_over_F7=err,newton_step_norm=delta)
            history.append(rec)
            if err<1e-15 and delta<1e-30:
                return dict(status='numerical six-node target',
                            mass=numeral(mass),real_controls=[numeral(v*scale) for v in y.entries()[1:]],
                            seventh_cosine=numeral(-h[6,0]/(2*h[7,0])),last=rec,steps=len(history))
            if not math.isfinite(delta):
                raise ValueError('singular Newton correction')
            # Row equilibration is held fixed throughout this trial. It
            # gives every harmonic comparable weight, without rewarding a
            # continuation which shrinks the physical top Fourier coefficient.
            row_scales=[sum(jac[i,k]**2 for k in range(6)).sqrt() for i in range(6)]
            def score(vals):
                return max(abs(float(v/s)) for v,s in zip(vals.entries(),row_scales))
            base=score(f)
            fraction=min(1.,1/max(1.,delta))
            for _ in range(10):
                proposal=(y+A(fraction)*step).mid()
                try:
                    _,_,trial,_=path.evaluate(proposal)
                    ff,_=normalized(trial)
                    if score(ff)<base*(1-.01*fraction):
                        break
                except (ArithmeticError,ValueError,ZeroDivisionError):
                    pass
                fraction*=.5
            else:
                raise ValueError('backtracking limit')
            rec['accepted_fraction']=fraction
            y=proposal
            accepted+=1
        except (ArithmeticError,ValueError,ZeroDivisionError) as e:
            failure=str(e)
            break
    return dict(status=failure or 'Newton iteration limit',steps=len(history),accepted=accepted,
                first=history[:1],last=history[-1:],minimum_residual_over_F7=
                min((r['max_equation_residual_over_F7'] for r in history),default=None))


def follow(path, initial, direction, cap, max_step):
    y, start_info, _ = path.refine(initial, normal=column([1,0,0,0,0,0]), plane=initial)
    tang, sv, _ = path.frame(y)
    if tang[0,0]*direction < 0:
        tang = -tang
    initial_diag = diagnostics(path, y, start_info)
    smallest = min([abs(float(x)) for x in initial_diag['quotient_root_cosines']], default=math.inf)
    minimum = initial_diag
    sv_min = sv
    step = min(.025, max_step)
    limits = [[float(c),float(c)] for c in [start_info[0], *[v*start_info[1] for v in y.entries()[1:]]]]
    # 1/4 is in the spectral window but distinct from the fixed T5 roots.
    winning_x = A(1)/4
    old_g = residual_g(start_info[2], winning_x)
    seen = []
    rejected = 0
    accepted = 0
    hits = []
    status = 'step cap'
    previous_info = start_info
    last_nonzero = None
    for turn in range(cap):
        pred = (y + A(step)*tang).mid()
        try:
            end, info, nstep = path.refine(pred, normal=tang, plane=pred)
            new_tangent, new_sv, _ = path.frame(end)
            align = (tang.transpose()*new_tangent)[0,0]
            if align < 0:
                new_tangent, align = -new_tangent, -align
            if align < .83 or norm(end-pred) > .40*step:
                raise ValueError('large bend')
        except (ArithmeticError,ValueError,ZeroDivisionError):
            step *= .4
            rejected += 1
            if step < 2e-7:
                status = 'minimum step'
                break
            continue
        accepted += 1
        sv_min = min(sv_min, new_sv)
        dg = diagnostics(path, end, info)
        if abs(float(dg['real_controls'][-1]))>1e-14:
            last_nonzero = dg
        new_g = residual_g(info[2], winning_x)
        if new_g*old_g < 0:
            weight = old_g/(old_g-new_g)
            try:
                six, six_info, _ = path.refine((y+weight*(end-y)).mid(), target=winning_x, cap=24)
                hits.append(diagnostics(path, six, six_info))
                status = 'sixth target reached'
            except (ArithmeticError, ValueError, ZeroDivisionError):
                status = 'unresolved sign-changing interval'
                hits.append(dict(bracket=[diagnostics(path,y,previous_info),dg]))
            break
        value = min([abs(float(x)) for x in dg['quotient_root_cosines']], default=math.inf)
        if value < smallest:
            smallest, minimum = value, dg
        for k, v in enumerate([dg['mass'], *dg['real_controls']]):
            limits[k] = [min(limits[k][0], float(v)), max(limits[k][1], float(v))]
        if turn % 6 == 0:
            seen.append(end)
        if len(seen)>5 and min(norm(end-p) for p in seen[:-3]) < .25*step:
            status = 'near previously sampled point'
            break
        y, tang, old_g, previous_info = end, new_tangent, new_g, info
        step = min(max_step, step*(1.5 if align>.97 and nstep<=7 else 1.08))
    return dict(direction=direction, status=status, accepted=accepted, rejected=rejected,
                minimum_scaled_jacobian_singular=float(sv_min), limits=limits,
                last=diagnostics(path,y,previous_info), minimum_abs_residual_root=minimum, hits=hits,
                last_nonzero=last_nonzero)


def anchors():
    rows=json.loads((SEVEN/'harmonics/five_node_solutions.json').read_text())['refined']
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--anchors',type=int,nargs='+',default=[0])
    p.add_argument('--directions',type=int,nargs='+',default=[-1,1],choices=[-1,1])
    p.add_argument('--steps',type=int,default=8)
    p.add_argument('--max-step',type=float,default=.25)
    p.add_argument('--bits',type=int,default=256)
    p.add_argument('--direct',action='store_true',
                   help='also try a six-equation Newton correction from each anchor')
    p.add_argument('--direct-six',action='store_true',
                   help='use the closest sampled nonzero WR1 fit as a seed for the six roots of T6')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--member',type=Path,help='write the first successful six-node decimal input')
    args=p.parse_args()
    ctx.prec=args.bits
    start=perf_counter()
    path=BranchPath()
    rows=anchors()
    res=dict(bits=args.bits,n=N,controls=['mu','eta','Re(kappaL)','Re(kappaR)','zeta'],
             arclength_step_attempt_cap=args.steps,maximum_step=args.max_step,branches=[])
    for i in args.anchors:
        y=path.start(rows[i])
        branch=dict(anchor=i,anchor_mass=rows[i]['mass'],paths=[])
        res['branches'].append(branch)
        if args.direct:
            try:
                v,info,nstep=path.refine(y,target=A(1)/4,cap=35)
                branch['direct']=dict(steps=nstep,**diagnostics(path,v,info))
            except (ArithmeticError, ValueError, ZeroDivisionError) as e:
                branch['direct']=str(e)
        for direction in args.directions:
            route=follow(path,y,direction,args.steps,args.max_step)
            fallback=route.pop('last_nonzero')
            if args.direct_six and fallback is not None:
                seed=route['minimum_abs_residual_root']
                if abs(float(seed['real_controls'][-1]))<1e-14:
                    seed=fallback
                route['six_node_refit']=dict(from_mass=seed['mass'],from_real_controls=seed['real_controls'],
                                             **direct_six_nodes(path,seed))
                fit=route['six_node_refit']
                if fit['status']=='numerical six-node target' and args.member:
                    a,b,l,r,z=fit['real_controls']
                    args.member.write_text(json.dumps(dict(n=N,mass=fit['mass'],mu=a,eta=b,
                                                           kappaL=[l,'0'],kappaR=[r,'0'],zeta=z),indent=2)+'\n')
                    args.member=None
            branch['paths'].append(route)
            res['elapsed_seconds']=round(perf_counter()-start,3)
            args.output.write_text(json.dumps(res,indent=2)+'\n')
            result=route['minimum_abs_residual_root']['quotient_root_cosines']
            print(i,direction,route['status'],route['accepted'],result[:1],flush=True)


if __name__=='__main__':
    main()
