"""Exact rational/support audit; no many-body diagonalization."""
from fractions import Fraction as F
import itertools
import json
import math
from pathlib import Path

n=2
local=list(itertools.product(("W","A","B","XA","XB"),range(n+1)))
states=list(itertools.product(local,repeat=3))
supports=[]; counts=[]
for edge in range(3):
    left,right=edge,(edge+1)%3
    source={s for s in states if s[left]==("W",n) and s[right]==("W",0)}
    targets={s for s in states if (s[left],s[right]) in
             ((("XA",n),("B",0)),(("XB",n),("A",0)))}
    assert not source & targets
    supports.append(source|targets)
    counts.append(dict(sources=len(source),targets=len(targets)))
for a,b in itertools.combinations(supports,2):assert not a&b
costs=[F(173,110),F(359,230),F(927,1000),F(11,7),F(1),F(1,70)]
assert max(costs)==F(173,110)
delta=F(691,397)-max(costs)
assert delta==F(7329,43670)
# Rational bound sqrt(2)<99/70 makes positivity exact without float arithmetic.
assert F(99,70)**2>2
exact=[delta-F(99,70)*lam for lam in (F(1,10),F(1,20))]
assert all(x>0 for x in exact)
# 1/sqrt(2)<71/100 gives a rational interlacing-gap lower bound.
assert 2*F(71,100)**2>1
clock_gap=F(985,794)-F(71,100)
assert clock_gap>2*delta
fields=[lam*lam/F(400000000) for lam in (F(1,10),F(1,20))]
full_band=[lower-6*field for lower,field in zip(exact,fields)]
assert all(x>0 for x in full_band)
out=dict(scope="exact finite selected-sector support and rational gap bound",
         head_clock_labels=len(states),edge_support_counts=counts,
         distinct_port_supports_disjoint=True,total_port_norm="sqrt(2)",
         charged_gap_lower=str(delta),charged_gap_lower_decimal=float(delta),
         clock_gap_rational_lower=str(clock_gap),low_band_dimension=64,
         complete_selected_sector_dimension=60**3,
         odd_energy_rational_lower_using_sqrt2_lt_99_over70=list(map(str,exact)),
         odd_energy_decimal_lower=[float(delta)-math.sqrt(2)*x for x in (.1,.05)],
         full_selected_low_band_gap_rational_lower=list(map(str,full_band)))
Path(__file__).with_name("three_cell_parity_check.json").write_text(json.dumps(out,indent=2)+"\n")
print(json.dumps(out,indent=2))
