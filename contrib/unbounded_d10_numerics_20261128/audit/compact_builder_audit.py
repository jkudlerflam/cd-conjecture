"""Compare researcher's compact basis operator with independently built H.

Imports researcher code only as the implementation under test. The reference
is the separately written boson-coordinate Hamiltonian and dense spectrum.
"""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = '1'
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import numpy as np
import scipy.linalg as la
import scipy.sparse.linalg as sla

from independent_checks import gap_bath

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'compute' / 'gap_response.py'
spec = importlib.util.spec_from_file_location('implementation_under_test', SOURCE)
compact = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compact)


def audit(N, V):
    H, C, coordinates = gap_bath(N, V)
    Hc, Cc, bars = compact.build_bath(N, V)
    index = {tuple(b): j for j, b in enumerate(bars)}
    own_bars = []
    for x in coordinates:
        g = np.bincount(x, minlength=N)
        own_bars.append(tuple(np.cumsum(g)[:-1] + np.arange(N - 1)))
    permutation = np.array([index[b] for b in own_bars])
    delta = Hc[permutation][:, permutation] - H
    assert delta.nnz == 0
    assert np.array_equal(C, Cc[permutation])
    energies, U = la.eigh(H.toarray())
    o = abs(U[:, 0])
    oc, raw_norm = compact.analytic_ground(N, V, bars)
    analytic_energy = compact.analytic_energy(N, V)
    analytic_alpha = compact.analytic_alpha(N, V)
    alpha = float((o * o) @ C[:, 0])
    ground_error = la.norm(oc[permutation] - o)
    assert ground_error < 3e-13
    assert abs(raw_norm - 1) < 3e-13
    assert abs(analytic_energy - energies[0]) < 3e-13
    assert abs(analytic_alpha - alpha) < 3e-13
    X = (C - alpha) * o[:, None]
    amplitudes = U[:, 1:].T @ X
    G = amplitudes.T @ (amplitudes / (energies[1:] - energies[0])[:, None])
    gamma = np.fft.fft(G[:, 0]).real
    rhs = (Cc[:, 0] - analytic_alpha) * oc
    op = sla.LinearOperator(Hc.shape, matvec=lambda x: Hc @ x - analytic_energy * x + oc * (oc @ x))
    y, info = sla.cg(op, rhs, rtol=2e-13, atol=0)
    assert info == 0
    obs = compact.observables(Cc, oc, y, analytic_alpha)
    gamma_error = max(abs(gamma - obs['gamma']))
    assert gamma_error < 4e-13
    return dict(N=N, V=V, dimension=len(o), matrix_difference_nnz=delta.nnz,
                contacts_equal=True, analytic_ground_error=float(ground_error),
                raw_ground_norm=raw_norm, energy_error=float(abs(analytic_energy - energies[0])),
                alpha_error=float(abs(analytic_alpha - alpha)),
                gamma_max_error=float(gamma_error), cg_residual=float(la.norm(op @ y - rhs)))


def main():
    records = [audit(N, V) for N, V in ((2, 1), (2, 3), (3, 2), (4, 1),
                                       (4, 2), (3, 5), (5, 3), (4, 4), (6, 6))]
    out = dict(timestamp=datetime.now(timezone.utc).isoformat(),
               checked_source=str(SOURCE.relative_to(HERE.parent)),
               checked_source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
               reference='independent_checks.gap_bath; separate boson-coordinate enumeration, dense complete spectrum',
               records=records)
    (HERE / 'compact_builder_audit.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
