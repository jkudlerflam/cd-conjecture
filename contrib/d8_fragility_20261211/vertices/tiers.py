"""Domain-wall tiers of the one-cell (right-cell) part of H4: E_j = <w_j|H_R|w_j>, w_j = 0^{j+1}1^{n-j-1}
(single disagreement between R_j and R_{j+1}); also its low eigenvalues. Units |T00| and lambda^2 g^4.
usage: python3 tiers.py MEMBER...  (updates summary.json)"""
import json, sys
import numpy as np
from cellblocks import op_matrix
from analyze import HERE
summ = json.loads((HERE / "summary.json").read_text())
for name in sys.argv[1:]:
    d = json.loads((HERE / f"model_{name}.json").read_text()); n = d["n"]; s = d["abs_T00_in_lambda2g2_units"]
    R = [t for t in d["H4_normal_ordered_over_absT00"] if t[0] and all(p >= n for p in t[0] + t[1])]
    HR = op_matrix(R, 2 * n, list(range(n, 2 * n)))
    tiers = []
    for j in range(n - 1):
        st = int("0" * (j + 1) + "1" * (n - j - 1), 2)
        tiers.append(HR[st, st])
    ev = np.linalg.eigvalsh(HR)
    e = summ.setdefault(name, {})
    e["tiers_over_absT00"] = tiers
    e["tiers_abs_lambda2g4"] = [x * s for x in tiers]
    e["right_cell_eigs"] = ev.tolist()
    print(name, "tiers/|T00|:", " ".join(f"{x:.4e}" for x in tiers), "| abs:", " ".join(f"{x*s:.4e}" for x in tiers))
    print("   lowest right-cell eigenvalues /|T00|:", " ".join(f"{x:.3e}" for x in ev[:6]))
(HERE / "summary.json").write_text(json.dumps(summ, indent=1) + "\n")
