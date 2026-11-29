"""Follow one observed n=5 branch across kappaR=0, then delete that swap.

The input is the retained 30-mass IAS partial5 output. At nearby simple
rational masses refit only three real controls, leaving kappaR exactly
zero. Chiral lifts use only the remaining LL native transition.
"""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy import optimize

from inverse import Inverse, literal_diagnostics, onsite
from partial import direct_fit


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("ias",type=Path)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    r=json.loads(args.ias.read_text())["masses"]
    m0,m1=1.87,1.88
    a,b=[np.array(r[str(m)]["branches"][1]["real_controls"]) for m in (m0,m1)]
    def controls(m):
        inv=Inverse(5,m)
        seed=((m1-m)*a+(m-m0)*b)/(m1-m0)
        x,err=direct_fit(inv,seed/inv.scale)
        assert err<1e-11
        return inv,x
    def rr(m):
        inv,x=controls(m)
        return inv.scale*x[3]
    mc=optimize.brentq(rr,m0,m1,xtol=1e-15)
    inv0,xc=controls(mc)
    init=xc*inv0.scale
    tests=[str(round(mc,13)),"15/8","47/25","62/33","1.8785","1.87853","201/107"]
    records=[]
    for literal in tests:
        m=float(Fraction(literal))
        inv=Inverse(5,m)
        # Continue the remaining F0,F1,F2 equations. F3 can now move.
        def f(v):
            return (inv.tab[:3]@inv.monomials(np.r_[v,0.]))/inv.scales[:3]
        def jac(v):
            return (inv.dtab[:3,:3]@inv.monomials(np.r_[v,0.]))/inv.scales[:3,None]
        fit=optimize.root(f,init[:3]/inv.scale,jac=jac,tol=1e-12)
        real=inv.scale*fit.x
        # Preserve exact deletion of both real and imaginary RR generators.
        best=None
        for precision in (8,9,10,12,15):
            y=[*np.round(real,precision),0.]
            for phase in (1e-9,3e-9,1e-8,3e-8,1e-7):
                ctrl=np.array(y,dtype=complex)
                ctrl[2]+=1j*phase
                obs=literal_diagnostics(inv.t,onsite(inv.basis,ctrl),samples=384)
                key=(obs["count"],obs["pair_chord"])
                if best is None or key>best[0]:
                    best=key,dict(n=5,mass=literal,mu=str(ctrl[0].real),eta=str(ctrl[1].real),
                                  kappaL=[str(ctrl[2].real),str(phase)],kappaR=["0","0"]),obs
        records.append(dict(input=best[1],observations=best[2]))
    out=dict(mass_bracket=[m0,m1],crossing_mass=mc,central_reciprocal_controls=init.tolist(),
             reduced_refits=records)
    args.output.write_text(json.dumps(out,indent=2)+"\n")
    for rec in records:
        o=rec["observations"]
        print(rec["input"],o["count"],o["pair_chord"],min(map(abs,o["slopes"]),default=None))


if __name__=="__main__":
    main()
