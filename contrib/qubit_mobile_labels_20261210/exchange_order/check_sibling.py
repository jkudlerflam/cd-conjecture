"""Cross-check: own microscopic chain + Schur code (micro.py) vs the sibling algebra.py recursion
(resonant_liquids/higher_jets.series), orders 6 and 7, q=1,3, several L and alpha/beta; and the
independent leading.py K_m matrix at order 6."""
import sys, json
import numpy as np
from micro import hierarchy, default_jets, maxabs
sys.path.insert(0, '/tmp/cd-conjecture/contrib/qubit_resonant_liquids_20261116')
from higher_jets import series
import leading as Ld
rows = []
for q in (1, 3):
    for L in (12, 13, 14):
        for al, be in ((0, 0), (0.3+0.4j, 0.7-0.2j)):
            w, F, info = hierarchy(L, default_jets(q, alpha=al, beta=be), 7)
            w2, K, _ = series(L, q, al, be, order=7)
            assert (w == w2).all()
            e6 = maxabs(F[2]-K[2]); e7 = maxabs(F[3]-K[3])
            _, H = Ld.matrix(L, q, w, alpha=al, shift=False)
            eL = maxabs(F[2].toarray()-H.toarray())
            rows.append(dict(q=q, L=L, alpha=str(al), beta=str(be), err6_vs_sibling=e6, err7_vs_sibling=e7, err6_vs_leading=eL))
            print(rows[-1], flush=True)
            assert max(e6, e7, eL) < 1e-8
json.dump(rows, open('check_sibling.json', 'w'), indent=1)
