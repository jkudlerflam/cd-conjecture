#!/usr/bin/env python3
"""Independent n=3 leading-symbol audit for the same d=7 monomials.

This runs small rational 16x16 and numerical 3x3 algebra, never the
4096-state/full-64-Fock n=3 resolvent (that belongs on IAS).
"""
from __future__ import annotations
from fractions import Fraction as F
import hashlib
import itertools
import json
import math
from pathlib import Path
import time

import numpy as np

# These are the auditor's frozen first-checkpoint routines, not author code.
from audit_d7 import exact_hopping, projected_physical_controls


ZERO=(F(0),F(0))


def cadd(x,y):return x[0]+y[0],x[1]+y[1]
def cmul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def cscale(x,a):return a*x[0],a*x[1]


def pmul(x,y):
    z=[ZERO for _ in range(len(x)+len(y)-1)]
    for i,a in enumerate(x):
        for j,b in enumerate(y):z[i+j]=cadd(z[i+j],cmul(a,b))
    return z


def polynomial_from_symbol(t,m):
    """det[(1+q²)M+(1+iq)² T+(1-iq)² T^T], ascending coefficients."""
    entries=[]
    for i in range(3):
        row=[]
        for j in range(3):
            symmetric=t[i][j]+t[j][i]
            row.append([cadd(m[i][j],(symmetric,F(0))),
                        (F(0),2*(t[i][j]-t[j][i])),
                        cadd(m[i][j],(-symmetric,F(0)))])
        entries.append(row)
    result=[ZERO]*7
    for p in itertools.permutations(range(3)):
        sign=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
        term=pmul(pmul(entries[0][p[0]],entries[1][p[1]]),entries[2][p[2]])
        result=[cadd(a,cscale(b,sign)) for a,b in zip(result,term)]
    assert all(z[1]==0 for z in result)
    out=[z[0] for z in result]
    assert len(out)==7 and out[-1]
    return out


def evaluate(poly,q):
    out=F(0)
    for c in reversed(poly):out=out*q+c
    return out


def exact_certificate(poly):
    grid=[F(i,16) for i in range(-64,65)]
    boxes=[]
    for lo,hi in zip(grid[:-1],grid[1:]):
        flo,fhi=evaluate(poly,lo),evaluate(poly,hi)
        assert flo and fhi
        if flo*fhi>0:continue
        for _ in range(55):
            mid=(lo+hi)/2
            fm=evaluate(poly,mid)
            assert fm
            if flo*fm<0:hi,fhi=mid,fm
            else:lo,flo=mid,fm
        boxes.append((lo,hi))
    assert len(boxes)==6, boxes
    assert all(boxes[i][1]<boxes[i+1][0] for i in range(5))
    # Degree six and six disjoint sign changes prove all roots are real/simple.
    z=[]
    for lo,hi in boxes:
        q=(lo+hi)/2
        z.append(((1-q*q)/(1+q*q),2*q/(1+q*q),hi-lo))
    products=[]
    for i in range(6):
        for j in range(i,6):
            x,y,r=z[i];xx,yy,rr=z[j]
            products.append(((i,j),x*xx-y*yy,x*yy+y*xx,r+rr))
    floor=F(1,40)
    for (_,x,y,r),(_,xx,yy,rr) in itertools.combinations(products,2):
        assert (x-xx)**2+(y-yy)**2>(floor+r+rr)**2
    return dict(root_boxes=[[str(lo),str(hi)] for lo,hi in boxes],
                six_roots_real_and_simple=True,all_21_unordered_pair_sums_distinct=True,
                exact_minimum_pair_chord_lower_bound=str(floor)), boxes


def main():
    start=time.perf_counter()
    t=exact_hopping(3)
    diagonal=list(map(F,("-.025212","-.033668","-.042124")))
    off=[(F("-.022573"),F(".000002")),(F(".012062"),F(".000004"))]
    m=[[ZERO for _ in range(3)] for _ in range(3)]
    for i in range(3):m[i][i]=(diagonal[i],F(0))
    for i in range(2):m[i][i+1]=off[i];m[i+1][i]=(off[i][0],-off[i][1])
    assert diagonal[0]+diagonal[2]==2*diagonal[1]
    poly=polynomial_from_symbol(t,m)
    cert,boxes=exact_certificate(poly)
    tn=np.array(t,dtype=float)
    mn=np.array([[complex(float(x),float(y)) for x,y in row] for row in m])
    alpha=(5-math.sqrt(5))/20
    p=np.array([1-alpha,.5,alpha])
    eta=(float(diagonal[0])-float(diagonal[2]))/(1-2*alpha)
    mu=float(diagonal[1])-.5*eta
    kappaL=(.5*mn[0,1]-alpha*mn[1,2])/(.25-alpha*alpha)
    kappaR=(.5*mn[1,2]-alpha*mn[0,1])/(.25-alpha*alpha)
    projected,projection_residual=projected_physical_controls(3)
    assembled=mu*projected['N']+eta*projected['NL'] \
        +kappaL.real*projected['swapL']+kappaL.imag*projected['swapL_imag'] \
        +kappaR.real*projected['swapR']+kappaR.imag*projected['swapR_imag']
    assert np.max(abs(assembled-mn))<1e-15
    ks=[2*math.atan(float((lo+hi)/2)) for lo,hi in boxes]
    roots=[]
    for k in ks:
        h=mn+tn*np.exp(1j*k)+tn.T*np.exp(-1j*k)
        hp=1j*tn*np.exp(1j*k)-1j*tn.T*np.exp(-1j*k)
        values,u=np.linalg.eigh(h)
        i=int(np.argmin(abs(values)))
        velocity=float(np.vdot(u[:,i],hp@u[:,i]).real)
        roots.append(dict(k=k,band_index=i,eigenvalue_residual=float(abs(values[i])),slope=velocity,
                          other_eigenvalues=[float(values[j]) for j in range(3) if j!=i]))
    assert len([r for r in roots if r['slope']>0])==3
    assert len([r for r in roots if r['slope']<0])==3
    determinant_resid=0.0
    # Compare independent rational polynomial with actual physical matrices.
    for q in [F(i,16) for i in range(-64,65)]:
        k=2*math.atan(float(q))
        h=mn+tn*np.exp(1j*k)+tn.T*np.exp(-1j*k)
        determinant_resid=max(determinant_resid,
            abs(np.linalg.det(h)-float(evaluate(poly,q)/(1+q*q)**3)))
    phases=[np.exp(1j*(ks[i]+ks[j])) for i in range(6) for j in range(i,6)]
    pairgap=min(abs(z-zz) for z,zz in itertools.combinations(phases,2))
    magnitudes=[abs(mu+eta),abs(mu),abs(kappaL),abs(kappaR)]
    quadratures=[abs(mu+eta),abs(mu),abs(kappaL.real),abs(kappaL.imag),abs(kappaR.real),abs(kappaR.imag)]
    out=dict(
        model='gpt-6-astra',reasoning='max',
        scope='Independent n=3 finite leading-symbol and physical-control audit; no arbitrary-n/CFT theorem',
        physical_d=7,control_family='Independent complex LL and RR swaps; no WR1 projector',
        weak_real_controls=6,literal_offdiagonal_conjugate_pairs=11,
        T_exact=[[str(x) for x in row] for row in t],
        M_exact=[[dict(real=str(x),imag=str(y)) for x,y in row] for row in m],
        polynomial_ascending_exact=[str(x) for x in poly],certificate=cert,
        physical_controls=dict(mu=mu,eta=eta,kappaL=dict(real=kappaL.real,imag=kappaL.imag),
                               kappaR=dict(real=kappaR.real,imag=kappaR.imag),zeta=0),
        physical_projection_residual=float(np.max(abs(assembled-mn))),
        physical_projection_full_Fock_residuals=projection_residual,
        roots=roots,minimum_abs_physical_slope=min(abs(r['slope']) for r in roots),
        minimum_pair_chord_numerical=float(pairgap),determinant_match_residual=float(determinant_resid),
        weak_literal_matrix_unit_magnitude_ratio=max(magnitudes)/min(magnitudes),
        weak_real_Hermitian_quadrature_coefficient_ratio=max(quadratures)/min(quadratures),
        scalar_mass=2,Delta=2-2*math.cos(math.pi/5),alpha4=alpha*alpha,
        self_energy_status='Exact common-real-carrier transpose cancellation at lambda^2 g^2; IAS physical comparison separate',
        runtime_seconds=time.perf_counter()-start,
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    )
    target=Path(__file__).with_suffix('.json')
    target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
