"""Compare exact-charge literal n=5 data to the independent algebraic certificate."""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("literal",type=Path)
    ap.add_argument("certificate",type=Path)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    data, = json.loads(args.literal.read_text())["cases"]
    peer = json.loads(args.certificate.read_text())
    base = peer["controls"]
    assert data["inputs"]["n"]==base["n"]==5 and data["inputs"]["mass"]==float(base["mass"])
    assert data["inputs"]["charges"]==[0,1] and not data["full_fock"]
    assert data["inputs"]["walk_phases_rad"]=={"A":[0,0],"B":[0,0]}
    assert data["inputs"]["port"]=={"AB":[-1,0],"BA":[1,0]}
    assert data["inputs"]["conversion_phase_rad"]==0
    six = dict(mu=float(base["mu"]),eta=float(base["eta"]),kL_re=float(base["kappaL"][0]),
               kL_im=float(base["kappaL"][1]),kR_re=float(base["kappaR"][0]),
               kR_im=float(base["kappaR"][1]))
    assert six==data["controls_tau"]
    h, t0 = data["T_over_alpha4"], peer["T"]
    discrepancies = [abs(Fraction(h["real"][i][j])-Fraction(t0[i][j]))+
                     abs(Fraction(h["imag"][i][j])) for i in range(5) for j in range(5)]
    roots = data["band"]["roots"]
    certified = sorted(peer["roots"],key=lambda r:r["k"])
    assert len(roots)==len(certified)==peer["simple_real_momenta"]==8
    for (angle,band,slope,_,_), tab in zip(roots,certified):
        assert band==tab["band_inertia"]["negative"] and slope*tab["physical_slope_decimal"]>0
    angles = [r[0] for r in roots]
    slopes = [r[2] for r in roots]
    result = dict(n=5, mass=2, physical_d=7, finite_order="lambda^2 g^2",
                  input_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                for p in (args.literal,args.certificate)},
                  alpha4=data["alpha4"],energy_unit="tau=lambda^2 g^2 alpha4, cell momentum",
                  payloads_checked=data["code_states"], total_payloads=2**10,
                  active_words=sum(b["excited_words"] for b in data["charge_blocks"]),
                  max_gram_error=max(b["gram_error"] for b in data["charge_blocks"]),
                  max_relative_solve_residual=max(max(b["relative_solve_residuals"]) for b in data["charge_blocks"]),
                  max_T_entry_error_vs_exact=float(max(discrepancies)), simple_crossings=8,
                  other_nonreal_degree=peer["finite_nonreal_degree"],literal_momenta=angles,
                  max_momentum_error_vs_peer=max(abs(a-r["k"]) for a,r in zip(angles,certified)),
                  literal_slopes_tau=slopes,
                  max_slope_error_vs_peer=max(abs(v-r["physical_slope_decimal"]) for v,r in zip(slopes,certified)),
                  literal_pair_chord=data["band"]["pair_sum_chord_min"],
                  peer_pair_chord_lower=peer["pair_product_chord"]["lower_decimal"],
                  literal_min_abs_slope_tau=min(map(abs,slopes)),
                  scope="exact physical charge 0/2 reduction; tests 11 payloads for the one-body matrix")
    args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
