"""Complete-intersection search for prescribed reciprocal Fermi cosines.

For n=4 there are four real controls and four adjustable Laurent
coefficients. The highest adjustable coefficient is affine. Substituting
it leaves equations of degree 2,3,4 in three unknowns. A Macaulay matrix
and a multiplication pencil enumerate approximate isolated solutions
when its numerical rank and the affine basis permit. Exact certification
of any retained candidate is a separate operation.
"""
from collections import defaultdict
from itertools import product
from math import prod
from pathlib import Path
import argparse
import json
import sys
import time

import numpy as np
from scipy import linalg, optimize

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'inverse_search'))
from inverse import Inverse, calibration, literal_diagnostics, onsite


def monomials(variables, degree):
    return sorted((ex for ex in product(range(degree+1), repeat=variables)
                   if sum(ex) <= degree), key=lambda ex: (sum(ex),ex))


def multiply(left, right):
    result = defaultdict(float)
    for alpha, a in left.items():
        for beta, b in right.items():
            result[tuple(i+j for i,j in zip(alpha,beta))] += a*b
    return dict(result)


def affine_substitution(inv, target, scaling, fixed):
    variables = inv.n - 1
    adjustable = [i for i in range(4) if i not in fixed]
    pivot = max(adjustable, key=lambda i: abs(inv.normal[i]))
    free = [i for i in adjustable if i != pivot]
    assert len(free)==variables
    offset = np.zeros(4)
    for i, value in fixed.items():
        offset[i] = value
    offset[pivot] = (target[-2]-inv.normal@offset)/inv.normal[pivot]
    lift = np.zeros((4,variables))
    for j,i in enumerate(free):
        lift[i,j] = scaling
        lift[pivot,j] = -scaling*inv.normal[i]/inv.normal[pivot]
    zero = (0,)*variables
    affine = []
    for i in range(4):
        row = {zero:offset[i]}
        for j,b in enumerate(lift[i]):
            if b:
                row[tuple(int(k==j) for k in range(variables))] = b
        affine.append(row)
    substitutions = []
    for powers in inv.powers:
        poly = {zero:1.}
        for i,degree in enumerate(powers):
            for _ in range(degree):
                poly = multiply(poly,affine[i])
        substitutions.append(poly)
    equations = []
    for degree in range(2,inv.n+1):
        q = inv.n-degree
        row = defaultdict(float)
        row[zero] = -target[q]
        for a,p in zip(inv.tab[q],substitutions):
            if a:
                for exponent,value in p.items():
                    row[exponent] += a*value
        scale = max(map(abs,row.values()))
        equations.append({key:v/scale for key,v in row.items() if v and sum(key)<=degree})
    return equations,offset,lift


def solve_quotient(equations):
    m = len(equations)
    degrees = [max(map(sum,poly)) for poly in equations]
    quotient_size = prod(degrees)
    degree = sum(d-1 for d in degrees)+1
    terms = monomials(m,degree)
    ix = {ex:i for i,ex in enumerate(terms)}
    rows = []
    for d,poly in zip(degrees,equations):
        for shift in monomials(m,degree-d):
            row = np.zeros(len(terms))
            for exponent,c in poly.items():
                row[ix[tuple(a+b for a,b in zip(shift,exponent))]] += c
            rows.append(row/linalg.norm(row))
    mat = np.array(rows)
    _, singular, vh = linalg.svd(mat, full_matrices=True, lapack_driver='gesvd')
    rank = len(terms)-quotient_size
    null = vh[-quotient_size:].T
    lower = sum(sum(e)<degree for e in terms)
    _,_,choice = linalg.qr(null[:lower].T, mode='economic', pivoting=True)
    choice = choice[:quotient_size]
    base = null[choice]
    pencils = []
    for i in range(m):
        plus = [ix[tuple(a+int(j==i) for j,a in enumerate(terms[k]))] for k in choice]
        pencils.append(null[plus])
    linear = np.einsum('i,ijk->jk',np.sqrt(np.array([2,3,5][:m])),np.array(pencils))
    eigen,ev = linalg.eig(linear,base)
    with np.errstate(invalid='ignore',divide='ignore'):
        bv = base@ev
        roots = np.array([np.sum(np.conj(bv)*(p@ev),axis=0)/np.sum(abs(bv)**2,axis=0)
                          for p in pencils]).T
    diagnostics = dict(variables=m, degrees=degrees, macaulay_degree=degree,
        matrix_shape=list(mat.shape),expected_quotient_size=quotient_size,
        singular_value_nonzero_edge=float(singular[rank-1]),
        singular_value_zero_edge=float(singular[rank]) if rank<len(singular) else 0.,
        basis_cond=float(np.linalg.cond(base)),pencil_finite=int(np.isfinite(eigen).sum()))
    return roots,diagnostics


def refine(equations, x):
    m=len(x)
    powers=sorted(set().union(*(p.keys() for p in equations)))
    jac_powers=sorted(set(powers).union(tuple(d-int(i==j) for j,d in enumerate(p))
                                        for p in powers for i,v in enumerate(p) if v))
    cols={p:i for i,p in enumerate(jac_powers)}
    degree=np.asarray(jac_powers,dtype=int)
    coeff=np.zeros((m,len(jac_powers)))
    jac=np.zeros((m,m,len(jac_powers)))
    for row,poly in enumerate(equations):
        for p,value in poly.items():
            coeff[row,cols[p]]=value
            for i,v in enumerate(p):
                if v:
                    pp=tuple(d-int(i==j) for j,d in enumerate(p))
                    jac[row,i,cols[pp]]=v*value
    def terms(y):
        return np.prod(y**degree, axis=1)
    fit=optimize.root(lambda y:coeff@terms(y),x,jac=lambda y:jac@terms(y),method='lm',
                      options=dict(ftol=1e-15,xtol=1e-15,gtol=1e-15,maxiter=250))
    return fit.x, float(np.max(abs(coeff@terms(fit.x))))


def solve_one(inv, target, fixed, scaling, samples=600):
    equations,offset,lift=affine_substitution(inv,target,scaling,fixed)
    roots,diag=solve_quotient(equations)
    realish=[q.real for q in roots if np.all(np.isfinite(q)) and
             np.max(abs(q.imag)) < .06*(1+np.max(abs(q.real)))]
    best=None
    seen=[]
    for seed in realish:
        x,err=refine(equations,seed)
        if err>1e-10 or any(linalg.norm(x-z)<1e-8*(1+linalg.norm(x)) for z in seen):
            continue
        seen.append(x)
        u=offset+lift@x
        physical=u*inv.scale
        obs=literal_diagnostics(inv.t,onsite(inv.basis,physical),samples)
        if best is None or obs['count']>=best['reciprocal_count']:
            split=inv.chiral_candidates(u,obs['count']==2*inv.n)
            key=(split['count'],split['pair_chord'])
            if best is None or key>(best['count'],best['pair_chord']):
                best=dict(reciprocal_count=obs['count'],reciprocal_controls=physical.tolist(),
                          reduced_residual=err,**split)
    return dict(**diag,realish_count=len(realish),unique_refined_real=len(seen),
                scaling=scaling,best=best)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--masses',nargs='+',type=float,default=[2.])
    parser.add_argument('--scales',nargs='+',type=float,default=[1.])
    parser.add_argument('--targets',type=int,default=1)
    parser.add_argument('--seed',type=int,default=291129)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    start=time.monotonic()
    cal=calibration()
    inv3=Inverse(3,2.)
    known=np.array([-.04535390459113089,.02337180918226178,-.056099316004715585,.03962946959457919])/inv3.scale
    target3=inv3.tab@inv3.monomials(known)
    check=solve_one(inv3,target3,{3:known[3]},1.)
    assert check['best'] and check['best']['reciprocal_count']==6, check
    result=dict(calibration=cal,quotient_calibration=check,search=[])
    rng=np.random.default_rng(args.seed)
    for mass in args.masses:
        inv=Inverse(4,mass)
        for trial in range(args.targets):
            theta=(np.arange(4)+(np.array([.49,.32,.63,.46]) if trial==0 else rng.uniform(.16,.84,4)))*np.pi/4
            cosines=np.cos(theta)
            target=inv.target(cosines)
            for scaling in args.scales:
                rec=solve_one(inv,target,{},scaling)
                rec.update(mass=mass,target_cosines=cosines.tolist(),trial=trial)
                result['search'].append(rec)
            result['elapsed_seconds']=time.monotonic()-start
            args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        print(json.dumps({'mass':mass,'best':max((r['best']['count'] for r in result['search'] if r['mass']==mass and r['best']),default=0),'elapsed_seconds':result['elapsed_seconds']}),flush=True)


if __name__=='__main__':
    main()
