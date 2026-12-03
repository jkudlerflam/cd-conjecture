"""Independent seven-bit check using rational arithmetic and two compact charts."""
import argparse
from fractions import Fraction as F
import json
from math import floor
from pathlib import Path
import sys

CONTRIB = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CONTRIB / "d7_larger_n_20261129" / "audit"))
from algebraic_n5 import coefficient_enclosures, isolate_chart, strict_sign
from certify import summary_roots
from physical import onsite_matrix

sys.path.insert(0, str(CONTRIB / "d7_campaign_20261129"))
from seven_bit_transfer import clock_weight_bounds
from path_transfer import hopping_matrix


def check(data, bits=256, root_bits=60):
    n = data["n"]
    if n != 7:
        raise ValueError("the clock enclosure uses seven bits")
    scale = 2**bits
    mass, mu, eta = (F(data[key]) for key in ("mass","mu","eta"))
    kl, kr = ([F(x) for x in data[key]] for key in ("kappaL","kappaR"))
    intervals = clock_weight_bounds(bits)
    # w0=(2-2cos(2pi/9))/18, hence (2cos(pi/9))^2=4-18w0.
    assert mass > 0 and mass**2 > 4-18*intervals[0][0]
    weights = [F(floor(scale*(a+b)/2),scale) for a,b in intervals]
    profile_error = sum(max(abs(a-w),abs(b-w)) for (a,b),w in zip(intervals,weights))
    m = onsite_matrix(weights,mu,eta,kl,kr)
    exact = hopping_matrix(n,mass)
    t = [[F(floor(x*scale),scale) for x in row] for row in exact]
    # Each hopping error has spectral norm at most n/scale. Each physical
    # onsite row has one field entry and at most two exchange entries.
    err = 2*F(n,scale) + profile_error*(abs(eta)+2*sum(map(abs,kl+kr)))
    p, c = coefficient_enclosures(t,m,err,bits-16)
    assert strict_sign(p[-1])
    boxes, cover = [], {}
    for chart,coeff in (("tan",p),("cot",p[::-1])):
        found, cover[chart] = isolate_chart(coeff,root_bits)
        boxes.extend((chart,a,b) for a,b in found)
    result = summary_roots(boxes,p,c)
    slopes = [tuple(map(F,r["physical_slope_interval"])) for r in result["roots"]]
    speed = min(min(map(abs,v)) for v in slopes)
    chord = F(result["pair_product_chord"]["lower_bound"])
    root_chord = F(result["root_chord"]["lower_bound"])
    return dict(input=data, coefficient_bits=bits, root_bracket_bits=root_bits,
                integer_bounds_unit="1e-15", derivative_monotonicity_cover=cover,
                roots=len(boxes), positive_speeds=sum(a>0 for a,b in slopes),
                negative_speeds=sum(b<0 for a,b in slopes), pairs=result["unordered_pairs"],
                min_speed_lower=floor(speed*10**15), min_pair_chord_lower=floor(chord*10**15),
                min_root_chord_lower=floor(root_chord*10**15))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    results = json.dumps(check(json.loads(args.input.read_text())), indent=2)+"\n"
    if args.output:
        args.output.write_text(results)
    else:
        print(results, end="")
