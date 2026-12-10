# Skeptic review (WIP) -- range-3 qubit claims C1-C4

Status: started 2026-12-10. Audits of C1 (blocking), C2 (free-fermion bound), C3 (sublattice doubling), C4 (fixed-range compiler PROOF.md).
Verdicts will be filled in below as checks complete.

## Prior coverage found so far (pointers)
- C2: `contrib/unbounded_minimality_20261128/audit/FREE_RANGE.md` (q orbitals, fermionic displacement R: c <= qR; qubits q=1, R=r-1 sites-span => c <= r-1) and REPORT §9.134 / `codex/work_C169/PROOF.md` §5.1 ("range r" there = endpoint separation, so "c <= r" there = "c <= r-1" with r = number of sites). TJ c=2 example: C169 PROOF §5.3.
- C1: `contrib/counterexample_search/README.md` line ~81 already notes "Blocking the known c = 3/2 and 2 range-3 qubit chains lands at d = 4". C169 PROOF §3 treats the converse question (which blocked chains are B_2).
- C3: not found as a stated lemma; related: C126 permutation twist (REPORT ~l.1454), `contrib/qubit_wall_spacing_20261207/DOUBLING.md` (different construction).

## C4 first pass (by hand)
Lemmas 1-3 and the gap proof read line by line; no gap found so far in the logic (details below once numerics done).
Found a wrong sentence in compiler README "Claim": "an unbounded-c family on physical qubits at one fixed range exists if and only if one exists at fixed d<=8". The "only if" direction does not follow: blocking a range-16 qubit chain gives d = 2^15, not d <= 8. Correct form: exists at some fixed range iff exists at some fixed d.
