"""Increase the carrier length by opening the two edges of an inserted site.

The bypass edge of the original six-bit path closes as the two adjacent
edges of the physical seven-bit path open. This interpolates the carrier
before taking its resolvent. Only t=1 is a seven-bit physical candidate.
"""
import argparse
from functools import lru_cache
import json
from pathlib import Path
from flint import arb as A, arb_mat as Mat

from size_continuation import SizePath, column, ctx, ident, mass_threshold, numeral, seed


@lru_cache(None)
def geometry(slot):
    s=8
    old=[j for j in range(s) if j!=slot]
    old_edges=set(tuple(sorted((i,j))) for i,j in zip(old,old[1:]))
    new_edges=set((j,j+1) for j in range(s-1))
    def create(edges):
        return Mat(s*s,s*s,[-int(((i//s==j//s and tuple(sorted((i%s,j%s))) in edges)
                                    or (i%s==j%s and tuple(sorted((i//s,j//s))) in edges)))
                              for i in range(s*s) for j in range(s*s)])
    h0=create(old_edges)
    h1=create(new_edges)
    src0=Mat(s*s,1,[int(i==7*s+old[0]) for i in range(s*s)])
    src1=Mat(s*s,1,[int(i==7*s) for i in range(s*s)])
    return h0,h1-h0,src0,src1-src0,old[-2],old[0]


class CarrierPath(SizePath):
    def calculate(self,t,mass):
        n,s=7,8
        d=s*s
        h0,dh,v0,dv,last,first=geometry(self.slot)
        res=(h0+t*dh+2*mass*ident(d)).inv().mid()
        v=res*(v0+t*dv)
        vm=-2*res*v
        vt=res*(dv-dh*v)
        def project(x,axis):
            return Mat(d,n,[x[i,0] if (i//s if axis==0 else i%s)==j else 0
                            for i in range(d) for j in range(n)])
        u,w=project(v,0),project(v,1)
        ru,rw=res*u,res*w
        tr=(-2*u.transpose()*rw).mid()
        der_m=(-2*(project(vm,0).transpose()*rw+ru.transpose()*project(vm,1)
                   -2*ru.transpose()*rw)).mid()
        der_t=(-2*(project(vt,0).transpose()*rw+ru.transpose()*project(vt,1)
                   -ru.transpose()*dh*rw)).mid()
        def scale(m):
            return -((1-t)*m[last,first]+t*m[6,0])
        factor=scale(tr)
        dm=scale(der_m)
        dt=scale(der_t)+tr[last,first]-tr[6,0]
        return (tr/factor).mid(), ((der_m-tr*(dm/factor))/factor).mid(), \
               ((der_t-tr*(dt/factor))/factor).mid(), factor

    def data(self,t,y):
        mass=y[0,0] if self.fixed is None else self.fixed
        if not mass>mass_threshold(7):
            raise ValueError('mass below n=7 threshold')
        co=y.entries()[1:] if self.fixed is None else y.entries()
        if self.fixed is not None:
            key=t.mid().str(20,radius=False)
            if key not in self.fixed_carriers:
                self.fixed_carriers={key:self.calculate(t,mass)}
            tr,dm,dt,scale=self.fixed_carriers[key]
        else:
            tr,dm,dt,scale=self.calculate(t,mass)
        gen=[a+t*d for a,d in zip(self.g0,self.dg)]
        m=(1-t)*self.spectator
        for v,g in zip(co,gen):
            m+=v*g
        return m.mid(),tr,dm,gen,scale,Mat(7,7),dt,co


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--branch',default='low')
    p.add_argument('--slot',nargs='+',type=int,default=[1,2,3,4,5,6,0])
    p.add_argument('--spectator',default='2')
    p.add_argument('--bits',type=int,default=256)
    p.add_argument('--step',type=float,default=.06)
    p.add_argument('--max-steps',type=int,default=210)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    ctx.prec=args.bits
    root=Path(__file__).resolve().parents[2]/'d7_larger_n_20261129'
    y=column(seed(root,args.branch))
    records=[]
    for slot in args.slot:
        path=CarrierPath(slot,args.spectator)
        t,end,log=path.follow(y,step=args.step,max_steps=args.max_steps)
        info=path.diagnostics(A(1),end) if t==1 else None
        rows=dict(slot=slot,branch=args.branch,spectator=args.spectator,t=t,
                  log=log,physical_endpoint=info)
        if t!=1:
            rows['interpolated_coordinates']=[numeral(a) for a in end.entries()]
        records.append(rows)
        args.output.write_text(json.dumps(records,indent=2)+'\n')
        print(slot,t,None if info is None else info['other_real_cosines'],flush=True)


if __name__=='__main__':
    main()
