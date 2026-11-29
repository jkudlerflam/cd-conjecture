#!/usr/bin/env python3
"""Independent identity and interval audit of one restricted n3 obstruction.

The supplied coefficient formulas are verified against a separately
constructed determinant on a 4x4x4 unisolvent rational grid. Both sides
have degree at most three in each control, so this is an exact identity
check, not random testing. No spectral sweep is performed.
"""

from fractions import Fraction as F
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path
import time

import n3_exact as own


def evaluate_interval(poly, interval):
    answer=(F(0),F(0))
    for coefficient in reversed(poly):
        answer=own.interval_add(own.interval_product(answer,interval),(coefficient,coefficient))
    return answer


def main():
    started=time.perf_counter()
    source=Path(__file__).resolve().parents[1]/"restricted"/"TEAM_A_n3_slice.py"
    spec=importlib.util.spec_from_file_location("restricted_claim",source)
    claim=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(claim)
    t,_=own.path4()
    assert t==claim.T
    one_plus=[1,0,1]
    one_minus=[1,0,-1]
    powers_plus,powers_minus=[[1]],[[1]]
    for _ in range(3):
        powers_plus.append(own.p_mul(powers_plus[-1],one_plus))
        powers_minus.append(own.p_mul(powers_minus[-1],one_minus))
    count=0
    for mu,z,hop in itertools.product(map(F,(-1,0,1,2)),repeat=3):
        matrix=[[own.cq(mu+z*(1-i) if i==j else hop if abs(i-j)==1 else 0)
                 for j in range(3)] for i in range(3)]
        independently_computed=own.determinant_polynomial(t,matrix)
        cubic=claim.coefficient_values(mu,z,hop)
        tangent=[F(0)]*7
        for power,coefficient in enumerate(cubic):
            term=own.p_mul(powers_minus[power],powers_plus[3-power])
            tangent=own.p_add(tangent,[coefficient*x for x in term])
        assert independently_computed==tangent[::-1]
        count+=1
    reduction_count=0
    for r,z in itertools.product(map(F,(-1,0,1,2)),repeat=2):
        cubic=claim.coefficient_values(r*z,z,(claim.A*r+claim.B)*z)
        assert cubic[2]==0
        assert cubic[0]==z**3*claim.pval(claim.c,r)+z*claim.pval(claim.l,r)
        assert cubic[1]==z*z*claim.pval(claim.q,r)+claim.C1
        reduction_count+=1
    assert claim.a3>0 and claim.C1>0
    boxes=[(F(-1017,1000),F(-1015,1000)),(F(1,100),F(11,1000)),
           (F(1211,1000),F(1213,1000))]
    data=[]
    for box in boxes:
        qrange=evaluate_interval(claim.q,box)
        assert qrange[0]>0
        records=[]
        for s in (F(0),F(1)):
            polynomial=own.p_add([(-s*claim.a3-claim.C1)*v for v in claim.c],
                                 own.p_mul(claim.l,claim.q))
            assert polynomial[3]>0
            values=[own.value(polynomial[::-1],x) for x in box]
            assert values[0]*values[1]<0
            signs=[1 if x>0 else -1 for x in values]
            records.append(signs)
        assert records[0]==records[1]
        data.append(dict(r_box=[str(x) for x in box],Q_lower=str(qrange[0]),
                         signs_at_s_zero_one=records))
    mu_squared=-claim.l[1]/claim.c[3]
    rho_squared=-(claim.q[2]*mu_squared+claim.C1)/claim.a3
    assert mu_squared>0 and rho_squared>1
    result=dict(status="independent exact audit passed",source=str(source),
                source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                unisolvent_control_grid_size=count,reduced_identity_grid_size=reduction_count,
                uniform_interval_checks=data,z_zero_forced_rho_squared=str(rho_squared),
                scope="Real matched-swap n3 family, prescribed cosine root triple {-rho,0,rho}, 0<=rho<=1 only; not all real matched controls or independent complex swaps",
                elapsed_seconds=time.perf_counter()-started)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('status','unisolvent_control_grid_size','elapsed_seconds')},indent=2))


if __name__=='__main__':
    main()
