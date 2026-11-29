"""Tiny exact-interval sector-gap DP for the contact heat-kernel tail.

Only even N=V=4,6 are calculated. The source certificate is imported
read-only for its rational cosine enclosures. No many-body matrix is built,
and this does not perform a susceptibility integral or claim a uniform gap.
"""

from itertools import combinations
from pathlib import Path
import json
import time

from source_certificate import I, cospi


def minimum_interval(a, b):
    # min is monotone in every argument, so endpointwise min is rigorous
    # even when competing candidate energy intervals overlap.
    return I(min(a.lo, b.lo), min(a.hi, b.hi))


def sector_gap(N, ell):
    assert N % 2 == 0 and 0 <= ell < N
    L = 2*N
    residue = (ell+N*(L-1)//2) % L
    ground_indices = frozenset(range(N//2, 3*N//2))
    cost = [-2*cospi(N*(2*k-L+1)+2*ell, N*L) for k in range(L)]
    ground_energy = sum((-2*cospi(2*k-N+1, L) for k in range(N)), I.exact(0))
    dynamic = {(0, 0, 0): I.exact(0)}
    for k, epsilon in enumerate(cost):
        updated = dict(dynamic)
        for (count, total, changed), energy in dynamic.items():
            if count == N:
                continue
            flag = int(changed or (ell == 0 and k not in ground_indices))
            key = (count+1, (total+k) % L, flag)
            candidate = energy+epsilon
            updated[key] = (minimum_interval(updated[key], candidate)
                            if key in updated else candidate)
        dynamic = updated
    minimum = dynamic[(N, residue, int(ell == 0))]
    # Independent exhaustive minimization of the tiny Bethe subsets.
    enumerated_min = None
    state_count, candidates = 0, 0
    for indices in combinations(range(L), N):
        if sum(indices) % L != residue:
            continue
        state_count += 1
        if ell == 0 and frozenset(indices) == ground_indices:
            continue
        candidate = sum((cost[k] for k in indices), I.exact(0))
        enumerated_min = (candidate if enumerated_min is None
                          else minimum_interval(enumerated_min, candidate))
        candidates += 1
    assert minimum.lo == enumerated_min.lo and minimum.hi == enumerated_min.hi
    gap = minimum-ground_energy
    assert gap.lo > 0
    return dict(N=N, ell=ell, full_sector_dimension=state_count,
                excited_subsets=candidates, gap_over_t=gap.report(),
                exact_interval_match_to_enumeration=True)


def main():
    started = time.perf_counter()
    rows = [sector_gap(N, ell) for N in (4, 6) for ell in range(N)]
    result = dict(scope='Certified finite-sector energy gaps only; no uniform gap or susceptibility integral',
                  normalization='t=1, N=V even, q=2*pi*ell/N',
                  rows=rows, seconds=time.perf_counter()-started)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(seconds=result['seconds'],
                         rows=[dict(N=row['N'], ell=row['ell'],
                                    gap_over_t=row['gap_over_t']['lower'])
                               for row in rows]), indent=2))


if __name__ == '__main__':
    main()
