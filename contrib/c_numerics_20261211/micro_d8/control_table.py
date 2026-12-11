"""Leading-band numbers (units lambda^2 g^2) at the theorem's carrier controls and at the relaxed ones used here."""
import numpy as np
from band import transfer, carrier
from scan_controls import stats
rows = [("theorem", 2, 4.0, 4096., 0.125, 0.), ("theorem", 3, 4.0, 4096., 0.125, 0.),
        ("relaxed C (n=2)", 2, 0.75, 2.0, 0.3, 0.), ("relaxed C (n=3)", 3, 1.0, 2.0, 0.45, 1.),
        ("a=4,D=0 (n=2)", 2, 4.0, 0.0, 0.125, 0.), ("a=4,D=0 (n=3)", 3, 4.0, 0.0, 0.125, 0.)]
for name, n, a, D, w, term in rows:
    gap = np.linalg.eigvalsh(carrier(n+2, D, a, w, term)).min()
    T = transfer(n, D, a, w, term)
    cnt, vmin, bw = stats(T, 4096)
    sv = np.linalg.svd(T, compute_uv=False)
    print("%-16s n=%d a=%g D=%g w=%g term=%g  head gap=%.3f  F=%d  |H(k)|max=%.2e  v_min=%.2e  v_min/|H|=%.1e  sv(T)=%s"
          % (name, n, a, D, w, term, gap, cnt//2, bw, vmin, vmin/bw if bw else 0, np.array2string(sv, precision=2)))
