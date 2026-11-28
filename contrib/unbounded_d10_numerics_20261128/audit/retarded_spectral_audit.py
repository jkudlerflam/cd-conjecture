"""Check each retarded weight against its own independently diagonalized gap."""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = '1'
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import sys
import time
import numpy as np
from numpy.polynomial.chebyshev import chebval

from independent_checks import single_clock, selector
from source_kernel_audit import profile, sources

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'theory' / 'source_certificate.py'
spec = importlib.util.spec_from_file_location('spectral_formula_under_test', SOURCE)
theory = importlib.util.module_from_spec(spec)
spec.loader.exec_module(theory)


def midpoint(interval):
    return (interval.lo + interval.hi) / (2 * theory.SCALE)


def main():
    started = time.perf_counter()
    nu = selector(10)
    cells = {b: sources(b, nu) for b in (9, 10, 11)}
    d = profile([9, 11], cells) - profile([10, 10], cells)
    direct = {}
    mode_records = []
    for b in (9, 10, 11):
        h, eigenvalues, U = single_clock(b, nu)
        z = np.einsum('ir,sij,j->rs', U[:, 1:], h, U[:, 0])
        gaps = eigenvalues[1:] - eigenvalues[0]
        theoretical = theory.clock_spectral_sources(b)
        direct[b] = gaps, z
        for r, (gap, coefficients) in enumerate(theoretical):
            weight = np.array([np.dot(z[r, :len(z[r]) - k], z[r, k:])
                               * (1 if k == 0 else 2) for k in range(len(z[r]))])
            reference = np.array([midpoint(c) for c in coefficients])
            coefficient_error = max(abs(weight - reference))
            gap_error = abs(gaps[r] - midpoint(gap))
            assert coefficient_error < 2e-14
            assert gap_error < 2e-14
            mode_records.append(dict(b=b, excited_sine_mode=r + 2,
                                     delta=float(gaps[r]), delta_error=float(gap_error),
                                     weight_coefficient_error=float(coefficient_error)))
    examples = []
    for q in (0, .013, np.pi / 5, 1.37, np.pi):
        self_weight = abs(np.exp(1j * q * np.arange(len(d))) @ d) ** 2
        for x in (0, 1e-4, .1, 1, 100, 10000, 1e6):
            for power in (1, 3):
                actual = -self_weight
                tested = -self_weight
                for b, multiplicity in ((10, 2), (9, -1), (11, -1)):
                    gaps, z = direct[b]
                    transition_weight = abs(z @ np.exp(1j * q * np.arange(z.shape[1]))) ** 2
                    actual += multiplicity * np.sum(transition_weight / (1 + x * gaps) ** power)
                    for gap, coefficients in theory.clock_spectral_sources(b):
                        W = chebval(np.cos(q), [midpoint(c) for c in coefficients])
                        tested += multiplicity * W / (1 + x * midpoint(gap)) ** power
                error = abs(actual - tested)
                assert error < 3e-14
                assert actual >= -.011 - 1e-13
                examples.append(dict(q=float(q), x=x, power=power, direct=float(actual),
                                     polynomial=float(tested), absolute_error=float(error)))
    out = dict(timestamp=datetime.now(timezone.utc).isoformat(),
               python=platform.python_version(), executable=sys.executable, numpy=np.__version__,
               checked_source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
               mode_checks=mode_records, representative_K_checks=examples,
               maximum_delta_error=max(r['delta_error'] for r in mode_records),
               maximum_weight_coefficient_error=max(r['weight_coefficient_error'] for r in mode_records),
               maximum_K_error=max(r['absolute_error'] for r in examples),
               elapsed_seconds=time.perf_counter() - started,
               scope='Independent elementary h matrices and dense eigensystems, including mode-to-gap pairing; representative q,x checks support but do not replace the separate all-q,x rational certificate.')
    (HERE / 'retarded_spectral_audit.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps({k: out[k] for k in ('executable', 'python', 'numpy', 'maximum_delta_error', 'maximum_weight_coefficient_error', 'maximum_K_error', 'elapsed_seconds')}, indent=2))


if __name__ == '__main__':
    main()
