"""Continue five reciprocal Chebyshev zeros from six to seven clock bits.

Only the endpoint of the matrix interpolation is the original seven-bit
symbol. Values produced by Newton are numerical candidates. All determinant
interpolation, path resolvents and Newton solves use Arb ball arithmetic with
midpoint rounding between continuation steps.
"""
import argparse
from functools import lru_cache
import json
from pathlib import Path

from flint import arb as A, arb_mat as Mat, ctx


def ident(n):
    return Mat(n, n, [int(i == j) for i in range(n) for j in range(n)])


@lru_cache(None)
def grid(s):
    return Mat(s*s, s*s, [-int(abs(i//s-j//s) + abs(i%s-j%s) == 1)
                           for i in range(s*s) for j in range(s*s)]), ident(s*s)


@lru_cache(None)
def clock(n):
    s = n + 1
    w = [2*((A.pi()*(i+1)/(n+2)).sin())**2/(n+2) for i in range(s)]
    p = [sum(w[i+1:]) for i in range(n)]
    return [ident(n), Mat(n, n, [p[i] if i == j else 0
                                 for i in range(n) for j in range(n)]),
            Mat(n, n, [p[max(i, j)] if abs(i-j) == 1 else 0
                       for i in range(n) for j in range(n)]),
            Mat(n, n, [1-p[min(i, j)] if abs(i-j) == 1 else 0
                       for i in range(n) for j in range(n)])]


def carrier(n, mass):
    s = n+1
    dim = s*s
    h, eye = grid(s)
    res = (h+eye*(2*mass)).inv().mid()
    v = Mat(dim, 1, [res[i, n*s] for i in range(dim)])
    dv = -2*res*v
    def project(x, axis):
        return Mat(dim, n, [x[i, 0] if (i//s if axis == 0 else i%s) == j
                            else 0 for i in range(dim) for j in range(n)])
    u, w = project(v, 0), project(v, 1)
    ru, rw = res*u, res*w
    t = (-2*u.transpose()*rw).mid()
    dt = (-2*(project(dv, 0).transpose()*rw + ru.transpose()*project(dv, 1)
              - 2*ru.transpose()*rw)).mid()
    # One positive normalization of the whole symbol at each endpoint.
    scale = -t[n-1, 0]
    dscale = -dt[n-1, 0]
    return (t/scale).mid(), ((dt - t*(dscale/scale))/scale).mid(), scale


def embed(h, slot):
    n = h.nrows()+1
    return Mat(n, n, [0 if i == slot or j == slot else
                      h[i-int(i > slot), j-int(j > slot)]
                      for i in range(n) for j in range(n)])


def cheb_nodes(k):
    return [(A.pi()*(2*i+1)/(2*k)).cos().mid() for i in range(k)]


@lru_cache(None)
def mass_threshold(n):
    return 2*(A.pi()/(n+2)).cos()


def column(a):
    return Mat(len(a), 1, a)


def dots(h, deriv):
    inv = h.inv()
    det = h.det()
    return det, [det*(inv*g).trace() for g in deriv]


def length(v):
    return max(abs(float(x.mid())) for x in v.entries())


def numeral(x):
    return x.mid().str(58, radius=False)


class SizePath:
    def __init__(self, slot, spectator, nodes=None, fixed=None, mass_shift=0):
        self.nodes = cheb_nodes(5) if nodes is None else nodes
        self.fixed = fixed
        self.fixed_carriers = {}
        self.n = 7
        self.slot = slot
        self.mass_shift = A(mass_shift)
        self.g0 = [embed(g, slot) for g in clock(6)]
        self.g0[0][slot, slot] = 1
        self.g1 = clock(7)
        self.dg = [g1-g0 for g0, g1 in zip(self.g0, self.g1)]
        self.spectator = Mat(7, 7)
        self.spectator[slot, slot] = A(spectator)
        self.zs = [A(v) for v in ('-4','-2','-1.5','-1','1','1.5','2','4')]
        xs = [(a+1/a)/2 for a in self.zs]
        vand = Mat([[x**q for q in range(8)] for x in xs])
        self.vinv = vand.inv().mid()
        self.interp = (Mat([[x**q for q in range(8)] for x in self.nodes])
                       *self.vinv).mid()

    def data(self, t, y):
        mass = y[0,0] if self.fixed is None else self.fixed
        if self.fixed is None:
            co = [y[j,0] for j in range(1,5)]
        else:
            co = y.entries()
        if not mass > mass_threshold(7):
            raise ValueError('mass below n=7 threshold')
        u = (1-t)
        if self.fixed is None:
            t7, dt7, scale = carrier(7, mass)
        else:
            if 7 not in self.fixed_carriers:
                self.fixed_carriers[7] = carrier(7, mass)
            t7, dt7, scale = self.fixed_carriers[7]
        if t != 1:
            if not mass-self.mass_shift > mass_threshold(6):
                raise ValueError('mass below n=6 threshold')
            if self.fixed is None:
                tx, dtx, _ = carrier(6, mass-self.mass_shift)
            else:
                if 6 not in self.fixed_carriers:
                    self.fixed_carriers[6] = carrier(6, mass-self.mass_shift)
                tx, dtx, _ = self.fixed_carriers[6]
            t6, dt6 = embed(tx, self.slot), embed(dtx, self.slot)
            tr = (u*t6+t*t7).mid()
            dmass = (u*dt6+t*dt7).mid()
        else:
            t6, tr, dmass = None, t7, dt7
        gens = [a+t*d for a,d in zip(self.g0, self.dg)]
        m = u*self.spectator
        for v,g in zip(co, gens):
            m += v*g
        return m.mid(), tr, dmass, gens, scale, t6, t7, co

    def sample(self, t, y, tangent=False):
        m, tr, dmass, gens, scale, t6, t7, co = self.data(t,y)
        if tangent:
            mg = -self.spectator
            for v,g in zip(co, self.dg):
                mg += v*g
            dt = t7-t6
        vals, deriv = [], []
        for z in self.zs:
            h = m + z*tr + tr.transpose()/z
            dg = ([z*dmass+dmass.transpose()/z] if self.fixed is None else []) + gens
            if tangent:
                dg = dg+[mg+z*dt+dt.transpose()/z]
            det, jac = dots(h, dg)
            vals.append(det)
            deriv.append(jac)
        return (self.interp*column(vals)).mid(), (self.interp*Mat(deriv)).mid(), vals, scale

    def refine(self, t, y, tol=1e-35, allowed=12):
        steps = []
        for _ in range(allowed):
            f, jac, vals, scale = self.sample(t,y)
            step = jac.solve(-f).mid()
            error = length(step)
            steps.append(error)
            if error > 15 or not all(a.is_finite() for a in step.entries()):
                raise ValueError('large Newton step')
            y = (y+step).mid()
            if error < tol:
                return y, steps, vals, scale
        raise ValueError('Newton iteration limit')

    def follow(self, initial, step=0.02, min_step=1e-8, max_steps=250):
        t, y, fails = 0., initial, 0
        y, _, _, _ = self.refine(A(0), y)
        dt = step
        tang = None
        for count in range(max_steps):
            if tang is None:
                f, j, _, _ = self.sample(A(t), y, tangent=True)
                col = j.ncols()-1
                jac = Mat([[j[i,k] for k in range(col)] for i in range(col)])
                tang = jac.solve(-column([j[i,col] for i in range(col)])).mid()
            dt = min(dt, 1.-t)
            u = t+dt
            guess = (y+A(dt)*tang).mid()
            try:
                end, newton_steps, _, _ = self.refine(A(u), guess)
                if length(end-guess) > max(.015, 8*dt*length(tang)):
                    raise ValueError('long Newton correction')
            except (ValueError,ZeroDivisionError) as exc:
                fails += 1
                dt *= .5
                if dt < min_step:
                    return t, y, dict(steps=count,fails=fails,reason=str(exc))
                continue
            t, y, tang = u, end, None
            if t == 1.:
                return t, y, dict(steps=count+1,fails=fails)
            dt = min(step, dt*(1.65 if len(newton_steps) <= 6 else 1.2))
        return t, y, dict(steps=count+1,fails=fails,reason='step limit')

    def diagnostics(self, t, y):
        f, _, vals, scale = self.sample(t, y)
        poly = (self.vinv*column(vals)).entries()
        quot = poly[:]
        remainders = []
        for x in self.nodes:
            for i in range(len(quot)-2,-1,-1):
                quot[i] += x*quot[i+1]
            remainders.append(quot.pop(0))
        if len(quot) == 3:
            a,b,c = reversed(quot)
            disc = b*b-4*a*c
            if disc<0:
                rest = []
            else:
                # Root product supplies the smaller root without cancellation.
                large = -(b+(disc.sqrt() if b>=0 else -disc.sqrt()))/(2*a)
                rest = [numeral(large),numeral(c/(a*large))]
        else:
            import numpy as np
            qr = [float(v.mid()) for v in reversed(quot)]
            rest = [str(x.real) for x in np.roots(qr) if abs(x.imag)<1e-10]
        v = y.entries()
        if self.fixed is not None:
            v = [self.fixed]+v
        return dict(fixed_cosines=[numeral(x) for x in self.nodes],other_real_cosines=rest,
                    largest_remainder=max(abs(float(x)) for x in remainders),
                    quotient=[numeral(x) for x in quot],mass=numeral(v[0]),
                    real_controls=[numeral(x*scale) for x in v[1:]],
                    normalized=[numeral(x) for x in v])


def seed(path, branch):
    if branch in ('low','high'):
        if branch=='low':
            src = json.loads((path/'inverse_search/refined6.json').read_text())['input']
            ys = [src['mass'],src['mu'],src['eta'],src['kappaL'][0],src['kappaR'][0]]
        else:
            src = json.loads((path/'continuation/high_mass6.json').read_text())
            ys = src['real_controls_and_mass']
    else:
        src = json.loads((path/'data/uc29-a-five6-1435/results/five6.json').read_text())
        inp = src['brackets'][int(branch)]['result']
        ys = [inp['mass'],*inp['real_controls']]
    mass,*controls = map(lambda x: A(str(x)), ys)
    _,_,scale = carrier(6,mass)
    return [mass,*[v/scale for v in controls]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--branch', default='low')
    parser.add_argument('--slot', type=int, nargs='+', default=[0,6,3])
    parser.add_argument('--spectator', default='2')
    parser.add_argument('--max-step', type=float, default=.05)
    parser.add_argument('--steps', type=int, default=250)
    parser.add_argument('--bits', type=int, default=256)
    parser.add_argument('--mass-shift', default='0')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    ctx.prec = args.bits
    root = Path(__file__).resolve().parents[2]/'d7_larger_n_20261129'
    x0 = seed(root,args.branch)
    x0[0] += A(args.mass_shift)
    res = []
    for slot in args.slot:
        path = SizePath(slot,args.spectator,mass_shift=args.mass_shift)
        t,y,log = path.follow(column(x0),step=args.max_step,max_steps=args.steps)
        row=dict(branch=args.branch,slot=slot,spectator=args.spectator,
                 mass_shift=args.mass_shift,t=t,log=log)
        if t==1.:
            row['physical_endpoint']=path.diagnostics(A(1),y)
        else:
            row['interpolated_coordinates']=[numeral(x) for x in y.entries()]
        res.append(row)
        args.output.write_text(json.dumps(res,indent=2)+'\n')
        print(slot,t,log,row.get('physical_endpoint',{}).get('other_real_cosines'),flush=True)


if __name__=='__main__':
    main()
