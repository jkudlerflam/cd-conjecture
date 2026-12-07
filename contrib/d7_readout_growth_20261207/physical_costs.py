"""Check literal coefficient costs, compatible-ring selection and removal of WR1."""

import json
from pathlib import Path

from flint import arb, ctx

from chiral_fit import matrices, root_data
from certify import literal, lower_decimal

HERE = Path(__file__).resolve().parent


def compute(source):
    point = json.loads((HERE/source).read_text())
    n, g, lam = point["n"], arb(1)/10, arb(1)/1024
    angle = arb.pi()/(n+2)
    gap = literal(point["mass"])-2*angle.cos()
    w0 = 2*angle.sin()**2/(n+2)
    tau = (g*lam*w0)**2
    def bare(length):
        return 2*(1-(arb.pi()/(length+1)).cos())
    def secant(length):
        return (length+1)*bare(length)-length*bare(length+1)
    length = n+1
    nu = 2-(secant(length-1)+secant(length))/2
    sigma = (bare(length-1)-2*bare(length)+bare(length+1))/2
    gamma = sigma/(length+1)
    mu, eta, zeta = (literal(point[k]) for k in ("mu","eta","zeta"))
    swaps = [list(map(literal,point[k])) for k in ("kappaL","kappaR")]
    moduli = [sum(x*x for x in swap).sqrt() for swap in swaps]
    weak = list(map(abs,[mu,mu+eta,zeta]))
    epsilon = tau*(max(abs(mu),abs(mu+eta))+max(moduli)+abs(zeta))
    margin = sigma*(1-epsilon/gamma)-2*arb(2).sqrt()*lam
    assert gap > g and epsilon < gamma and margin > 0
    def spread(entries):
        entries = [abs(v) for v in entries if not v.is_zero()]
        return float((max(entries)/min(entries)).mid())
    all_weak = weak + [v for swap in swaps for v in swap]
    strong = [arb(1), g, lam, nu, nu+gap]
    omitted = {**point, "zeta":"0"}
    m,t,*_ = matrices(omitted)
    return dict(source=source, weak_real_quadrature_spread=spread(all_weak),
                weak_matrix_unit_spread=spread(weak+moduli),
                full_real_quadrature_spread=spread(strong+[tau*v for v in all_weak]),
                full_matrix_unit_spread=spread(strong+[tau*v for v in weak+moduli]),
                selector=dict(g="1/10", lam="1/1024", K=0, nu=nu.str(18), delta=gap.str(18),
                              tau=tau.str(18), active_gap_after_conversion_above=lower_decimal(gap-g),
                              wrong_cell_margin_above=lower_decimal(margin)),
                with_zeta_exactly_zero=root_data(m,t))


if __name__ == "__main__":
    ctx.prec=640
    rows = [compute(s) for s in ("points/six_chiral.json","continuation/seven_chiral.json")]
    (HERE/"physical_costs.json").write_text(json.dumps(rows,indent=2)+"\n")
    print(json.dumps(rows,indent=2))
