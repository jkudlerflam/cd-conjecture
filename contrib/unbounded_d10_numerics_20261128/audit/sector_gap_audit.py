"""Audit finite-sector gap DP against independent translation-orbit matrices."""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = '1'
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time
import numpy as np
import scipy.linalg as la
from independent_checks import gap_bath

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'theory' / 'heat_kernel_gaps.py'
RESULT = SOURCE.with_suffix('.json')


def main():
    started = time.perf_counter()
    claimed = json.loads(RESULT.read_text())['rows']
    rows = []
    for N in (4, 6):
        H, _, coordinates = gap_bath(N, N)
        occupancies = [tuple(np.bincount(x, minlength=N)) for x in coordinates]
        lookup = {g: k for k, g in enumerate(occupancies)}
        visited, orbits = set(), []
        for k, g in enumerate(occupancies):
            if k in visited:
                continue
            cycle = []
            current = g
            while True:
                j = lookup[current]
                if j in cycle:
                    break
                cycle.append(j)
                visited.add(j)
                current = current[1:] + current[:1]
            orbits.append(cycle)
        E0 = la.eigh(H.toarray(), eigvals_only=True, subset_by_index=(0, 0))[0]
        for ell in range(N):
            characters = []
            for orbit in orbits:
                if (len(orbit) * ell) % N:
                    continue
                v = np.zeros(H.shape[0], complex)
                v[orbit] = np.exp(2j * np.pi * ell * np.arange(len(orbit)) / N) / np.sqrt(len(orbit))
                characters.append(v)
            Q = np.array(characters).T
            assert la.norm(Q.conj().T @ Q - np.eye(Q.shape[1])) < 5e-14
            block = Q.conj().T @ (H @ Q)
            assert la.norm(block - block.conj().T) < 5e-14
            eigenvalues = la.eigvalsh(block)
            gap = eigenvalues[int(ell == 0)] - E0
            record = next(r for r in claimed if r['N'] == N and r['ell'] == ell)
            assert len(eigenvalues) == record['full_sector_dimension']
            error = abs(gap - record['gap_over_t']['lower'])
            assert error < 3e-14
            rows.append(dict(N=N, ell=ell, independent_sector_dimension=len(eigenvalues),
                             independent_gap=float(gap), interval_reported_gap=record['gap_over_t']['lower'],
                             absolute_error=float(error)))
    out = dict(timestamp=datetime.now(timezone.utc).isoformat(),
               checked_source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
               checked_result_sha256=hashlib.sha256(RESULT.read_bytes()).hexdigest(),
               method='Independent boson-coordinate H, explicit translation-orbit character bases, complete sector eigensystems',
               rows=rows, maximum_gap_error=max(r['absolute_error'] for r in rows),
               elapsed_seconds=time.perf_counter() - started,
               scope='Independent tiny N4,N6 finite-sector spectrum check; no uniform spectral gap.')
    (HERE / 'sector_gap_audit.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
