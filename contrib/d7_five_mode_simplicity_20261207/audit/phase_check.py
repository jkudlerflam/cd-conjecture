"""Rebuild two-phase Laurent coefficients and replay the fixed-background global bounds."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path
import sys

from flint import acb, arb, ctx

from stability import CONTRIB, center_data, scalar

PHASES = Path(__file__).resolve().parents[1] / "phases"
sys.path.insert(0,str(PHASES))
from phase_bound import cayley_maps, cover


def coefficients(d,real_radius=F(0)):
    m,bg,t,_=center_data(d)
    # Work in two phase coordinates at fixed reals, or expand around the
    # specified real center in four normalized displacements as well.
    variable_matrices = [bg[3],bg[5]]
    if real_radius:
        variable_matrices += [scalar(real_radius)*bg[i] for i in (0,1,2,4)]
    origin=(0,)*(1+len(variable_matrices))
    levels={0:{origin:acb(1)}}
    for i in range(7):
        following={}
        for mask, poly in levels.items():
            for j in range(7):
                bit=1<<j
                if mask&bit:
                    continue
                sign=(-1)**(mask>>(j+1)).bit_count()
                terms=[(0,1,t[i,j]),(0,-1,t[j,i]),(0,0,m[i,j])]
                terms.extend((k,1,b[i,j]) for k,b in enumerate(variable_matrices,1)
                             if not b[i,j].is_zero())
                dest=following.setdefault(mask|bit,defaultdict(lambda: acb(0)))
                for axis,step,x in terms:
                    if x.is_zero():
                        continue
                    sx=sign*x
                    for exps,c in poly.items():
                        ex=exps[:axis]+(exps[axis]+step,)+exps[axis+1:]
                        dest[ex]+=sx*c
        levels=following
    complete=levels[127]
    const=defaultdict(lambda: arb(0))
    remainder=defaultdict(lambda: arb(0))
    for exps,c in complete.items():
        q,u,v,*real=exps
        if q<0:
            continue
        assert (c-complete[(-q,)+exps[1:]].conjugate()).contains(0)
        if u+v>min(6,7-q):
            assert c.contains(0)
            continue
        if q==0 and (u+v)%2:
            assert c.contains(0)
            continue
        real,imag=(c.real,c.imag) if (u+v)%2==0 else (c.imag,c.real)
        assert imag.contains(0)
        if any(exps[3:]):
            remainder[q,u,v]+=abs(real).upper()
        else:
            const[q,u,v]=real
    tables=[[] for _ in range(8)]
    for (q,u,v) in sorted(set(const)|set(remainder)):
        tables[q].append((u,v,const[q,u,v]+arb(0,remainder[q,u,v].upper())))
    assert abs(complete[(7,)+origin[1:]])>0
    return tables


def run():
    d=json.loads((CONTRIB/"d7_seven_bit_retuning_20261203"/"witnesses"/"five_modes.json").read_text())
    d["kappaR"][1]="0"
    assert d["kappaL"][1]=="0"
    tables=coefficients(d)
    maps=cayley_maps()
    outer=(F("5e-9"),F("3e-8"))
    initial=tuple(map(F,(0,1,-1,1)))
    coarse={chart:cover(tables,maps,chart,initial,outer,110,4,F("1e-5"))
            for chart in ("left","right","center")}
    l,r,rr,ll=map(F,("4.96e-9","2.75e-8","4.19e-9",".894e-9"))
    charts={"left_strip":(l,outer[0],-outer[1],outer[1]),
            "right_positive":(0,l,r,outer[1]),"right_negative":(0,l,-outer[1],-r),
            "right_axis":(0,0,rr,outer[1]),"left_axis":(ll,outer[0],0,0)}
    fine={k:cover(tables,maps,"center",tuple(map(F,b)),(F(-1),F(-1)),78,8,outer[1])
          for k,b in charts.items()}
    return dict(fixed_unphased_background=d,precision_bits=ctx.prec,
                coefficient_method="subset determinant over Laurent and both phase powers",
                Vieta_and_Bernstein_cover_implementation="phases/phase_bound.py",
                coarse_chart_leaves={k:sum(v["leaves_by_test"].values()) for k,v in coarse.items()},
                refined_chart_leaves={k:sum(v["leaves_by_test"].values()) for k,v in fine.items()},
                ten_unit_root_necessary_strict_bounds=dict(both_ImL=str(l),both_ImR=str(r),
                                                            R_only=str(rr),L_only=str(ll)),
                pair_nonresonance_requires_at_least_one_nonzero_phase=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    ctx.prec=320
    txt=json.dumps(run(),indent=2)+"\n"
    if args.output:
        args.output.write_text(txt)
    else:
        print(txt,end="")
