"""Round the independent strip measurements. No SDP solver required."""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh
from speed import HERE, SCALE

STRIP = HERE.parent/"qubit_energy_vertex_20261219"
sys.path.insert(0, str(STRIP))
from flux_fit import read, SETS, regress, analyse


def moments(data, sub):
    d, b, p, q, r, s, C, H, J = data
    edge, mid = sub
    i = edge, edge
    j = mid, edge, edge
    vals = []
    for u in (slice(2), slice(2, 4)):
        A, B = regress(d[i], b[i], -C[i+(u, u)])[0]
        U, W = regress(p[j], q[j], H[j+(u, u)])[0]
        vals.extend([A, U, B, W])
    plus = J[j][..., :2, 2:]
    minus = J[j][..., 2:, :2].swapaxes(-1, -2)
    a = r[j].ravel()
    z = np.concatenate([v.reshape(-1, 4)/a[:, None] for v in (plus, minus)])
    g = (s[j]/r[j]).ravel()
    D = np.column_stack((np.ones(2*len(a)), np.r_[g, -g]))
    M, N = np.linalg.lstsq(D, z, rcond=None)[0].reshape(2, 2, 2)
    # Reproduce the whitened U flux norm used by the earlier analysis.
    top = eigvalsh(M.T@np.linalg.solve(vals[1], M), vals[5])[-1]**.5
    assert abs(top-analyse(data, sub)[1][3]) < 1.e-9
    for V in vals:
        np.testing.assert_allclose(V, V.T, atol=1e-12)
    return [np.rint(V*SCALE).astype(int).tolist() for V in vals+[M, N]]


if __name__ == "__main__":
    records = {}
    for name in ["even128", "even256", "odd256"]:
        data = read(STRIP/("flux_"+name+".csv"))
        for label, sub in SETS.items():
            records[name+" "+label] = moments(data, sub)
    (HERE/"inputs.json").write_text(json.dumps(records, indent=1)+"\n")
