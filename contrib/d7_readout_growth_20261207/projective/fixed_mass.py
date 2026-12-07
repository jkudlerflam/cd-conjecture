"""Polish five harmonics at fixed mass and continue the remaining constant.

This independent polish reuses the seven-by-seven grid LDL implementation;
it does not reuse the float projective coefficient table. The five square
Newton equations are F1=...=F5=0 at each mass. Decimal sign changes are a
search diagnostic. Exact-decimal root isolation supplies the final evidence.
"""

import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / 'd7_larger_n_20261129' / 'continuation'
sys.path.insert(0, str(OLD))
from refine6_decimal import carrier, dot, generators, inverse_det


N = 6
ZS = ('-3', '-2', '-1', '1', '1.5', '2', '3')


def literal(real, mass):
    return dict(n=N, mass=str(mass), mu=str(real[0]), eta=str(real[1]),
                kappaL=[str(real[2]), '0'], kappaR=[str(real[3]), '0'], zeta=str(real[4]))


class FixedMass:
    def __init__(self, mass):
        self.mass = mass
        t, dt = carrier(mass)
        self.scale = max(abs(x) for row in t for x in row)
        self.t = [[x/self.scale for x in row] for row in t]
        self.lead = inverse_det(self.t)[1]
        self.zs = list(map(D, ZS))
        self.interp = inverse_det([[D(1)]+[z**j+1/z**j for j in range(1, N+1)]
                                   for z in self.zs])[0]
        self.hoppings = [[[z*self.t[i][j]+self.t[j][i]/z for j in range(N)] for i in range(N)]
                         for z in self.zs]
        self.mass_generators = [[[(z*dt[i][j]+dt[j][i]/z)/self.scale for j in range(N)]
                                 for i in range(N)] for z in self.zs]
        c = D(2).sqrt()/2
        w = [(1-x)/8 for x in (c, D(0), -c, D(-1), -c, D(0), c)]
        self.bases = generators()+[[[D(i==j)*w[i] for j in range(N)] for i in range(N)]]

    def equations(self, q, with_mass=False):
        m = [[sum(x*b[i][j] for x,b in zip(q,self.bases)) for j in range(N)] for i in range(N)]
        vals, gradients = [], []
        for hop, dm in zip(self.hoppings, self.mass_generators):
            h = [[m[i][j]+hop[i][j] for j in range(N)] for i in range(N)]
            inv, det = inverse_det(h)
            vals.append(det)
            bases = [dm, *self.bases] if with_mass else self.bases
            gradients.append([det*sum(inv[j][i]*b[i][j] for i in range(N) for j in range(N))
                              for b in bases])
        f = [dot(row, vals) for row in self.interp]
        rows = self.interp if with_mass else self.interp[1:6]
        jac = [[dot(row, col) for col in zip(*gradients)] for row in rows]
        return f, jac

    def solve(self, initial):
        q = list(initial)
        for i in range(20):
            f, jac = self.equations(q)
            inv = inverse_det(jac)[0]
            step = [dot(row, f[1:6]) for row in inv]
            q = [v-dv for v,dv in zip(q,step)]
            if max(map(abs,step)) < D('1e-56'):
                break
            if i>2 and max(map(abs,q)) > 3*(1+max(map(abs,initial))):
                raise ArithmeticError('five-equation Newton left branch scale')
        else:
            raise ArithmeticError('five-equation Newton iteration limit')
        f, _ = self.equations(q)
        ratio = max(abs(v/self.lead) for v in f[1:6])
        lead_error = abs(f[6]/self.lead-1)
        if max(ratio,lead_error) > D('1e-29'):
            raise ArithmeticError('unresolved leading-harmonic accuracy')
        return dict(mass=self.mass, q=q, f0=f[0], f0_over_lead=f[0]/self.lead, residual=ratio,
                    lead_error=lead_error, scale=self.scale, iterations=i+1)


def unit_distance(a, b):
    return max(abs(x-y) for x,y in zip(a,b))/(1+max(map(abs,a))+max(map(abs,b)))


def endpoints(report, bracket):
    out = []
    for key in ('left', 'right'):
        mass, index = bracket[key]
        source = next(r for r in report['masses'] if r['mass']==mass)
        real = [D(str(v)) for v in source['branches'][index]['physical']]
        model = FixedMass(D(str(mass)))
        q = [x/model.scale for x in real]
        data = model.solve(q)
        if unit_distance(q, data['q']) > D('.01'):
            raise ArithmeticError('endpoint drift after polishing')
        out.append(data)
    a, b = out
    if a['f0']*b['f0'] >= 0:
        raise ArithmeticError('endpoint signs did not survive polishing')
    if dot(a['q'], b['q']) < 0:
        b['q'] = [-x for x in b['q']]
    return a, b


def shorten(rec):
    return dict(mass=str(rec['mass']), f0_over_F6=str(rec['f0_over_lead']),
                max_F1_to_F5_over_F6=str(rec['residual']), recovered_F6_relative_error=str(rec['lead_error']),
                physical=literal([v*rec['scale'] for v in rec['q']], rec['mass']))


def follow(report, bracket, steps):
    a, b = endpoints(report, bracket)
    history = []
    best = min((a,b), key=lambda d: abs(d['f0_over_lead']))
    for i in range(steps):
        # Bisection keeps continuation close to the previous real branch. Use
        # secant near the zero when neighbouring coefficients agree in scale.
        frac = a['f0']/(a['f0']-b['f0'])
        if i < 4 or frac < D('.065') or frac > D('.935'):
            frac = D('.5')
        next_mass = (1-frac)*a['mass']+frac*b['mass']
        q0 = [(1-frac)*u+frac*v for u,v in zip(a['q'],b['q'])]
        step = FixedMass(next_mass).solve(q0)
        drift = unit_distance(q0,step['q'])
        history.append(dict(mass=str(next_mass), f0_over_F6=str(step['f0_over_lead']),
                            normalized_correction=str(drift), iterations=step['iterations']))
        if drift > max(D('.01'), D('.5')*unit_distance(a['q'], b['q'])):
            raise ArithmeticError(f'branch correction {drift} too large at mass {next_mass}')
        if abs(step['f0_over_lead']) < abs(best['f0_over_lead']):
            best = step
        if abs(best['f0_over_lead']) < D('1.5'):
            break
        if step['f0']*a['f0'] > 0:
            a = step
        else:
            b = step
    return dict(bracket=bracket, best=shorten(best), left=shorten(a), right=shorten(b), history=history)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scan', type=Path, required=True)
    parser.add_argument('--brackets', nargs='+', type=int, required=True)
    parser.add_argument('--steps', type=int, default=12)
    parser.add_argument('--digits', type=int, default=90)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    report = json.loads(args.scan.read_text())
    result = dict(decimal_digits=args.digits, scan_file=args.scan.name, branches=[])
    with localcontext() as ctx:
        ctx.prec = args.digits
        for index in args.brackets:
            try:
                data = follow(report, report['candidate_brackets'][index], args.steps)
            except ArithmeticError as err:
                data = dict(error=str(err))
            result['branches'].append(dict(index=index, **data))
            args.output.write_text(json.dumps(result, indent=1)+'\n')
            print(index, data.get('error') or data['best']['f0_over_F6'], flush=True)


if __name__ == '__main__':
    main()
