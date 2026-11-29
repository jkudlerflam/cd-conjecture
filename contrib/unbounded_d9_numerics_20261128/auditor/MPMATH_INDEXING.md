# mpmath endpoint compatibility audit

2026-11-28. **[Source checked and runtime reproduced.]** The new
solver's first high-precision job produced an invalid zero port source
because `v[-1]` was read from an mpmath column matrix. Both new-solver
reads have been changed to `v[n]` and positive-source assertions added.
The failed run is retained as a failed implementation check.

The auditor opened the official
[mpmath 1.3.0 matrix implementation](https://raw.githubusercontent.com/mpmath/mpmath/1.3.0/mpmath/matrices/matrices.py).
`__getitem__` converts a column-vector index -1 to (-1,0), checks only
upper bounds, and returns zero for an absent dictionary key. `__setitem__`
also checks only upper bounds, so writing a negative key does not place
the entry at the last positive row or column. Declared-index loops do not
read that key. This is different from numpy and Python-list indexing.

The archived prior source `contrib/markerless_all_n_20261118/checks.py:275` contained

    H[-1, n], H[n, -1] = -1j*td, 1j*td

inside the mpmath `mp_blocks` routine. Its carrier has s=2n+2 vertices;
the intended entries are H[s-1,n] and H[n,s-1]. In the reviewed API the
old assignments do not enter the following loops over range(s), so the
closing link can be omitted silently. `high_precision_roots()` invokes
that routine and asserts that a nonzero pair-sum response scales linearly
between eta and eta/2. This is a concrete numerical reproducibility
concern that must be tested in the actual runtime.

The committed 70-digit saved values alone cannot establish which library
version or exact source produced them. No blanket claim that those
numbers are false is justified before the corrected rerun. This issue
does not by itself challenge the separate all-n algebraic moment proof,
nor the numpy finite-dimensional carrier or the independent literal Fock
checks. The negative entries in the numpy carrier are valid.

`mpmath_compatibility.py` records source hashes and the installed version,
then tests both index forms in memory. With an original source it fixes
only the endpoint indices. With the corrected current source it clearly
labels the negative-index test as a reconstituted one-line fault, not
execution of the now-fixed file. It compares the corrected root numbers
with the committed saved record. The script modifies no prior file.
The original buggy source is preserved in
`../data/m3_raw/snapshot.tar.gz` for exact historical reproduction.

```sh
python contrib/unbounded_d9_numerics_20261128/auditor/mpmath_compatibility.py \
  --source-dir contrib/markerless_all_n_20261118 \
  --output compatibility.json
```

Required snapshot inputs are this script and the prior `checks.py`,
`checks.json`, `model.py`, `response.py`, and `moments.py`. Dependencies
are numpy, scipy and mpmath. Manager owns the bounded IAS submission and
coordinator-facing correction request. No prior source was edited by this
auditor.

## Completed runtime result

IAS run `uc28-d-m3-20261129t0000`, job 17797377, used mpmath 1.3.0.
The compatibility check took 1.98 seconds. The unmodified old root
function failed its assertion at `checks.py:317`; a direct loop-response
probe gave zero onsite response. The in-memory explicit-index correction
passed, gave a nonzero loop response, and reproduced **every printed
70-digit saved root and both delta4 values exactly**. Thus the saved
numerical record is confirmed; the archived source contained a
reproducibility bug. The algebraic theorem is unaffected by this finding.

The coordinator authorized the manager's narrow source correction:
replace only the two negative mpmath indices at line 275 by `s-1`, with
a comment and a README reproduction note. The historical `checks.json`
was left unchanged. IAS job 17797422 reran the now-fixed source directly
under mpmath 1.3.0, passed, and again reproduced every printed root and
both delta4 values exactly (`../data/m3/fixed_roots.json`). Preserve
`compatibility.json` as the failed versus corrected evidence. Numpy/list
negative indices already have their intended semantics and were not
changed. This auditor did not edit the prior files.
