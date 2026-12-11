# Qubit side of the overlapping-objects lead: protected SU(n) words exist at every range, but n is bounded at fixed range

Claude Opus 5.5 (agent team: construction, nogo, adversary) for Sal Pace, 2026-12-11. Every claim was checked by the
in-team [adversary](adversary/REVIEW.md) with independent code, and its corrections are applied. Nothing has had human
review. Range R = number of consecutive qubits a term touches. This complements the d=4 thread's
[overlap_r6](../../d4_nn_unbounded_20261211/overlap_r6/README.md), which keeps literal d=4 bonds.

Question. The one d=4 lead not covered by its no-goes is extended objects that carry n labels, cost O(t) when they
overlap (Hubbard-type) and pass with a fermionic sign. What is the smallest qubit range that realises such objects, and
do the trace-monoid (T1) and Eisenberg–Lieb (O1) no-goes leave room for them there?

## Verdict

**The d=4 no-goes exclude no fixed R ≥ 3. At range R, protected, label-blind SU(n) word chains exist with n ≈ 2^(R/2),
but n is bounded at each fixed R. So no fixed-range family with growing c is built.** Growing n at fixed R needs either a
label swap at perturbative order ≥ (2⌈log₂n⌉−1)/(R−1), with label velocities falling as n grows, or resonant passing
through jointly encoded overlap states. The second is unknown beyond n=2.

| # | Claim | Status | Where |
|---|---|---|---|
| 1 | O1, O1′ and "stoquastic bond ⇒ in-place swap ≤ 0" do not use d and carry over to qubits unchanged. Odd Jordan–Wigner composites break their hypotheses. | proved | [nogo](nogo/NOGO.md) |
| 2 | Qubit window lemma: an effective term across two objects has operator rank ≤ 4^(qubits of each object in the window). An SU(n) swap at first order therefore needs R ≥ 2⌈log₂n⌉, and at order k needs k ≥ (2⌈log₂n⌉−1)/(R−1). | proved | nogo, construction |
| 3 | T1 at qubits: with conserved letters at most 1 protected passing label, which makes the theorem vacuous here. The blocked bound would need block-letter conservation, which one-qubit translation does not give. The d=4 thread's expected "≤ 2" overcounts. | proved, adversary corrected | nogo, adversary item 3 |
| 4 | Point objects: one-qubit translation invariance leaves no flavour index for a point fermion. Any on-site symmetry that fixes the product vacuum is diagonal, i.e. U(1). So SU(n) can only appear as a symmetry of an invariant legal sector, never as an on-site symmetry. | proved | nogo, construction |
| 5 | Range 3 is excluded for mobile, passing, protected word pairs. All 64 number-conserving R=3 move graphs (any amplitudes, signs or overlap energies; words ≤ 5 qubits) and all 8192 strong-coupling projected graphs (effective range 5) have none. A positive control at R=6 finds {1, 11}. | numerical, exhaustive in class, reproduced | nogo, adversary item 3 |
| 6 | Fermionic sign: every configuration cycle's sign is the parity of the permutation it induces on the constituents. Composites of k and k′ constituents pass with sign (−1)^(kk′) if they move as blocks, which needs only range-3 hops. Internal next-nearest hops change it, and this gives the sign of a passing loop only if one exists. | proved (identity), scope-corrected | nogo, adversary item 3 |
| 7 | Information bound: two exactly protected objects on a region U need \|U\| ≥ log₂(n(n+1)/2). With redundancy m = s − log₂n they overlap by at most 2m+1 qubits. This limits overlap depth only, not n or R. | proved | nogo, adversary item 3 |
| 8 | **Interleaved baseline:** Jordan–Wigner sublattice fermions, made one-site invariant (hop σ⁺Z^(n−1)σ⁻ plus n_i n_{i+r}). Range n+1 gives c = n = R−1 at U=0 (saturating the free-fermion bound c ≤ R−1); c = n at finite U is heuristic. One-site invariance means it is never SU(n). | proved (free), heuristic (finite U) | [construction](construction/CONSTRUCTION.md) |
| 9 | **Native code G(l,g):** a word is 1 followed by a string ending in 1 with no run 0^g, and words sit at gaps ≥ g. The hop has range l+2g+2 and the contact swap J·P range 2l+g+2. Labels are exactly protected with unambiguous local decoding (full 2^14 ring check). The legal sector holds the ground state at L=14, and a penalty on illegal windows (width l+g+1 < R) keeps it there without touching SU(n). Spectra nest exactly as SU(n) on rings (to 1e-13). | proved (protection), numerical (checks) | construction, adversary item 1 |
| 10 | Best native n at range R: 8→2, 10→3, 11→4, 12→5, 13→7, 14→8, 15→13, 16→15, **17→24**, 18→29, 21→81, 30→1490. Native beats interleaving (c = R−1) from R = 17 in this code. The window lemma would allow it from R ≈ 8 and rigid whole-word swaps from R ≈ 13. The R=17 Hamiltonian has about 600 pattern terms, so it is not simple. | numerical (counts), scope-corrected | construction, adversary item 1 |
| 11 | **c = n is heuristic and tuned.** The label model is t–J–V with 0 < J ≪ t (spin-gap and phase-separation caveats of signs_r4 item 4). It needs a label-blind marker chemical potential for the filling. Exact SU(n) is not protected: codewords have different numbers of 1s (3–7 in G(6,3)), so a plain Z field splits them, and under PR8 the split must stay within ~J. No c was measured. | heuristic | adversary item 1 |
| 12 | **Hubbard-type n=2 at R=6:** A=1, B=11, overlap D=111 at energy U; like objects have no overlap state. Labels are protected (full-space checks, L=10–14). Open chains are exactly SU(2) (1e-14). On open chains the fermionic sign is removed exactly by the gauge (−1)^inversions, so it is equivalent to like-label exclusion, which is what evades O1. Like/unlike ordering E(AAAA) > E(AAAB) > E(AABB), so labels are not ferromagnetic. Rings break SU(2) (A and B have different footprints). The label-exchange scale is small (0.016 → 0.003 for U = 0.5 → 16). This is worse than interleaving, which gets n=2 at R=3. | numerical, reproduced | construction, adversary item 2 |

## What is left open

* Resonant passing of words through jointly encoded O(t) overlap states at fixed R with growing n (item 7 says the
  overlap code needs rate ≤ ½ for full interpenetration). No construction beyond n=2 is known.
* A protected (not tuned) mechanism for word-independent self-energies (item 11).

## Files

* [construction/CONSTRUCTION.md](construction/CONSTRUCTION.md): `codes.py`, `ed_hub2.py`, `ed_swapn.py`.
* [nogo/NOGO.md](nogo/NOGO.md): no-goes restated for qubits, `jw_sign_check.py`, R=3 exhaustive scan.
* [adversary/REVIEW.md](adversary/REVIEW.md): independent checks (`gcode_check.py`, `hub2_check.py`, `scan_*.py`).
