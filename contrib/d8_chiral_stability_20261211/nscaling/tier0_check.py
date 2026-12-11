"""Check the tier-0 model (the single monomial c01 n_{R0} n_{R1}, c01 = actual coefficient) against the full actual H4
projection, for the members with extracted vertices.  Prints C_full, C_tier0_only, C_model."""
import sys, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "d8_fragility_20261211" / "rg"))
from apply import load_fermi, model_terms
res = []
for fermi, model in [(f"data/fermi_chiral_n{n}_e{e}_bpi_3.json", m) for n, e, m in
                     [(2, 4, "model_chiralrail_n2.json"), (2, 6, "model_chiralrail_n2.json"), (3, 9, "model_chiralrail_n3.json"),
                      (3, 10, "model_chiralrail_n3.json"), (4, 12, "model_chiralrail_n4_arb.json"), (4, 14, "model_chiralrail_n4_arb.json"),
                      (5, 11, "model_chiralrail_n5_arb.json"), (5, 18, "model_chiralrail_n5_arb.json")]]:
    fs, fd = load_fermi(fermi)
    two, _, md = model_terms("data/" + model)
    n = md["n"]
    C = lambda terms: float(np.abs(fs.dimless(np.where(fs.mis < fs.Lambda, fs.gamma_from_twobody(terms), 0))).max())
    full = C(two)
    c01 = [t for t in two if sorted([t[1], t[2]]) == [(1, 0), (1, 1)] and sorted([t[3], t[4]]) == [(1, 0), (1, 1)]]
    cval = sum(t[0] for t in c01) if c01 else 0.0
    model1 = C([(cval, (0, 0), (0, 1), (0, 1), (0, 0))])
    absT = float(md["abs_T00_in_lambda2g2_units"])
    r = dict(fermi=fermi, n=n, C_full=full, c01_over_absT00=cval, c01_abs=cval * absT, abs_T00=absT, C_model_c01=model1,
             ratio=full / model1, v_min=float(fs.av.min()))
    res.append(r)
    print(json.dumps(r))
json.dump(res, open(HERE / "data" / "tier0_check.json", "w"), indent=1)
