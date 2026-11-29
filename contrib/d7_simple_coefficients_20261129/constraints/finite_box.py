"""Independent physical weak coordinates, g, and Delta at finite conversion."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/'audit'))
from certify import clock, nice_floor
from quadratic_field import bounds


def bound(seed, row):
    n = seed['n']
    delta, g0 = F(seed['delta']), F(row['g'])
    d, h = 9*delta/10, 11*g0/10
    active_gap = d-h
    assert active_gap > 0
    scale = F(seed['scale'])
    if seed['unit']=='P':
        endpoint = clock(n)[1][0]
        scale /= endpoint**2
    upper_scale = bounds(scale)[1]
    field = max(abs(F(v)) for v in seed['fields'])
    swap = max(abs(F(a))+abs(F(b)) for a,b in seed['swaps'])
    background = upper_scale*(field+2*swap)
    mass_rate = 4*(2/(d**3*active_gap)+1/(d**2*active_gap**2))
    conversion_rate = 4*min(1/(d**2*active_gap**2),2*h/(d**5*(1-(h/d)**2)**2))
    conversion_rate += 3*background/g0
    gap = F(row['actual_endpoint_gap_lower_tau'])
    delta_width = nice_floor(min(delta/10,gap/(4*mass_rate)))
    g_width = nice_floor(min(g0/10,gap/(4*conversion_rate)))
    weak_width = nice_floor(gap/32)
    net = mass_rate*delta_width + conversion_rate*g_width + 8*weak_width
    assert net < gap
    return dict(g=str(g0),delta_halfwidth_walk=str(delta_width),
                g_halfwidth_walk=str(g_width),six_weak_halfwidth_nominal_tau=str(weak_width),
                nominal_endpoint_gap_lower_tau=str(gap),symbol_motion_upper_tau=float(net),
                pair_chord_lower=row['broad_pair_chord_lower'])


def main():
    seeds = json.loads((HERE/'audit'/'candidates.json').read_text())
    certs = json.loads((HERE/'audit'/'finite_certificates.json').read_text())
    output = {name:[bound(seeds[name],row) for row in rows
                    if row['root_count']==2*seeds[name]['n']] for name,rows in certs.items()}
    print(json.dumps(output,indent=2))


if __name__=='__main__':
    main()
