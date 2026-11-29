"""Refine an IAS five-pair seed at n=6 using decimal direct carrier derivatives.

The square-grid positive carrier uses banded LDL^T. Reciprocal det h(k)
is a real polynomial of degree 6 in x=cos(k), interpolated at seven real,
nonunit values z (including ±1). Newton solves its five physical zero
conditions for mass and four real fields/swaps. No Laurent search code is
imported. All matrix entries and controls here are in actual tau units.
"""
import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import time


def inverse_det(a):
    n=len(a)
    rows=[list(r)+[D(i==j) for j in range(n)] for i,r in enumerate(a)]
    det=D(1)
    for j in range(n):
        p=max(range(j,n),key=lambda i:abs(rows[i][j]))
        if p!=j:
            rows[p],rows[j]=rows[j],rows[p]
            det=-det
        pivot=rows[j][j]
        det*=pivot
        rows[j][j:]=[v/pivot for v in rows[j][j:]]
        for i,r in enumerate(rows):
            if i!=j and r[j]:
                x=r[j]
                r[j:]=[u-x*v for u,v in zip(r[j:],rows[j][j:])]
    return [r[n:] for r in rows],det


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),D(0))


def carrier(m):
    n,s=6,7
    dim=s*s
    l=[[D(0)]*dim for _ in range(dim)]
    diagonal=[]
    for i in range(dim):
        lo=max(0,i-s)
        for j in range(lo,i):
            hop=-int(i-j==s or (i-j==1 and i//s==j//s))
            l[i][j]=(hop-sum(l[i][k]*diagonal[k]*l[j][k] for k in range(lo,j)))/diagonal[j]
        diagonal.append(2*m-sum(l[i][k]**2*diagonal[k] for k in range(lo,i)))
        assert diagonal[-1]>0

    def solve(b):
        v=list(b)
        for i in range(dim):
            v[i]-=sum(l[i][j]*v[j] for j in range(max(0,i-s),i))
        v=[x/d for x,d in zip(v,diagonal)]
        for i in range(dim-1,-1,-1):
            v[i]-=sum(l[j][i]*v[j] for j in range(i+1,min(dim,i+s+1)))
        return v

    w=solve([D(i==n*s) for i in range(dim)])
    wp=[-2*y for y in solve(w)]
    def masked(v,j,axis):
        return [x if (a//s if axis==0 else a%s)==j else D(0) for a,x in enumerate(v)]
    u=[masked(w,j,0) for j in range(n)]
    v=[masked(w,j,1) for j in range(n)]
    du=[masked(wp,j,0) for j in range(n)]
    dv=[masked(wp,j,1) for j in range(n)]
    a=list(map(solve,u))
    b=list(map(solve,v))
    t=[[-2*dot(u[i],b[j]) for j in range(n)] for i in range(n)]
    dt=[[-2*(dot(du[i],b[j])+dot(a[i],dv[j])-2*dot(a[i],b[j])) for j in range(n)] for i in range(n)]
    return t,dt


def generators():
    # n=6 unbiased vacuum has w_j=(1-cos((j+1)pi/4))/8.
    u=D(2).sqrt()/2
    w=[(1-c)/8 for c in (u,D(0),-u,D(-1),-u,D(0),u)]
    assert abs(sum(w)-1)<D('1e-35')
    p=[sum(w[i+1:]) for i in range(6)]
    ell=p[1:]
    rr=[sum(w[:i+1]) for i in range(5)]
    return [[[D(i==j) for j in range(6)] for i in range(6)],
            [[p[i]*int(i==j) for j in range(6)] for i in range(6)],
            [[ell[min(i,j)] if abs(i-j)==1 else D(0) for j in range(6)] for i in range(6)],
            [[rr[min(i,j)] if abs(i-j)==1 else D(0) for j in range(6)] for i in range(6)]]


def interpolation(mesh,x):
    result=[]
    for i,u in enumerate(mesh):
        value=D(1)
        for j,v in enumerate(mesh):
            if i!=j:
                value*= (x-v)/(u-v)
        result.append(value)
    return result


def make_evaluator():
    zs=list(map(D,('-3','-2','-1','1','1.5','2','3')))
    mesh=[(z+1/z)/2 for z in zs]
    pos=[(10+2*D(5).sqrt()).sqrt()/4,(10-2*D(5).sqrt()).sqrt()/4]
    cosines=pos+[D(0),-pos[1],-pos[0]]
    weights=[interpolation(mesh,x) for x in cosines]
    gen=generators()

    def evaluate(params):
        mass,*xi=params
        t,dt=carrier(mass)
        onsite=[[sum(x*g[i][j] for x,g in zip(xi,gen)) for j in range(6)] for i in range(6)]
        vals=[]
        grads=[]
        for z in zs:
            h=[[onsite[i][j]+z*t[i][j]+t[j][i]/z for j in range(6)] for i in range(6)]
            dm=[[z*dt[i][j]+dt[j][i]/z for j in range(6)] for i in range(6)]
            inv,det=inverse_det(h)
            vals.append(det)
            grads.append([det*sum(inv[j][i]*g[i][j] for i in range(6) for j in range(6))
                          for g in [dm]+gen])
        f=[dot(row,vals) for row in weights]
        jac=[[dot(row,col) for col in zip(*grads)] for row in weights]
        inv_t,det_t=inverse_det(t)
        trace=sum(inv_t[j][i]*onsite[i][j] for j in range(6) for i in range(6))
        return f,jac,dict(det_T=str(det_t),fifth_harmonic=str(det_t*trace),
             sixth_cosine_given_five_exact=str(-trace/2-sum(cosines)),
             det_at_nodes=[str(v) for v in f],
             det_at_alternating_cosines=[str(dot(interpolation(mesh,x),vals)) for x in
                        (D(1),(1+D(5).sqrt())/4,(-1+D(5).sqrt())/4,
                         (1-D(5).sqrt())/4,(-1-D(5).sqrt())/4,D(-1))])
    return evaluate


def refine(initial,digits,steps):
    with localcontext() as ctx:
        ctx.prec=digits
        evaluate=make_evaluator()
        coords=list(map(D,initial))
        history=[]
        for i in range(steps):
            f,jac,diag=evaluate(coords)
            inv,_=inverse_det(jac)
            shift=[dot(row,f) for row in inv]
            history.append(dict(max_abs_shift=str(max(map(abs,shift))),
                         max_abs_equation_over_F5=str(max(map(abs,f))/abs(D(diag['fifth_harmonic'])))))
            coords=[v-dv for v,dv in zip(coords,shift)]
            if max(map(abs,shift)) < D(10)**(-digits//2):
                break
        f,jac,diag=evaluate(coords)
        signs=[D(val)>0 for val in diag['det_at_alternating_cosines']]
        assert all(a!=b for a,b in zip(signs,signs[1:]))
        assert max(map(abs,f))<abs(D(diag['fifth_harmonic']))*D('1e-16')
        return dict(decimal_digits=digits,initial=initial,history=history,
               real_controls_and_mass=[str(v) for v in coords],end=diag)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ias',type=Path,default=Path(__file__).resolve().parents[1]/'data/uc29-a-five6-1435/results/five6.json')
    p.add_argument('--bracket',type=int,default=1,choices=[0,1,2])
    p.add_argument('--digits',type=int,default=75)
    p.add_argument('--steps',type=int,default=10)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    begin=time.monotonic()
    bracket=json.loads(args.ias.read_text(),parse_float=str)['brackets'][args.bracket]
    anchor=bracket['result']
    result=refine([anchor['mass'],*anchor['real_controls']],args.digits,args.steps)
    result.update(left=bracket['left'],right=bracket['right'],elapsed_seconds=time.monotonic()-begin)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(result['real_controls_and_mass'],result['end']['sixth_cosine_given_five_exact'])
