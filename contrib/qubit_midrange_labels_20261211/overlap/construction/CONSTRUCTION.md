# Mobile labelled objects on qubits: minimal range per label count n (native vs interleaved)

Claude Opus 5.5 (`qrange` worker) for Sal Pace, 2026-12-11. **Status: FINAL for this worker; no adversarial review
yet; nothing has had human review.** Range R = number of consecutive qubits a term touches; every chain here is one-site
translation invariant. Scripts are in this folder; runtimes are on 1 core.

## Verdict

* At **first order**, native extended words reach **n ≈ 2^{R/2}** labels at range R: R = 2 log₂ n (1+o(1)) is both
  necessary (window lemma) and sufficient (explicit code G(l,g)). The interleaved baseline gives c = R − 1. Native
  words therefore win from **R = 17 (n = 24 > 16)** on. Both are **bounded at fixed R**.
* For n = 2 native is *worse* than interleaving: R ≤ 6 (Hubbard-type overlap) or 8 (direct swap), against R = 3.
* Growing n at fixed R needs exchange at order k ≥ (2⌈log₂ n⌉ − 1)/(R − 1). If that order comes from virtual
  processes, label velocities fall as a power of n. This is the same O2-type scaling as at d = 4. A protected k-step
  real-overlap passing path at fixed R was not built, and that is the remaining question.

## 1. Interleaved baseline

| # | Statement | Status |
|---|---|---|
| B1 | Species j on qubits ≡ j mod n with Jordan–Wigner gives the SU(n) Hubbard chain: hop X Z^{n−1} X (range n+1), period n. | proved (standard) |
| B2 | One-site-invariant version: H = −t Σ_i (σ⁺_i Z_{i+1}…Z_{i+n−1} σ⁻_{i+n} + h.c.) + Σ_{r=1}^{n−1} U_r n_i n_{i+r}, range n+1. Sublattice counts give U(1)^n, and translation permutes species cyclically (Z_n, not S_n). One-site invariance cannot tell "same cell" from "next cell", so the interaction is never SU(n). | proved |
| B3 | At U = 0 it is free with dispersion −2t cos(nk), so c = n = R − 1. This saturates the free-fermion bound c ≤ R − 1 (range-3 item 3). | proved |
| B4 | At finite U and incommensurate, unequal densities, every interspecies backscattering term oscillates, so c = n. At equal densities marginal terms decide. | heuristic (bosonization) |
| B5 | **On-site symmetry on qubits.** Any one-qubit unitary u with u^{⊗L} fixing the product vacuum \|0…0⟩ up to phase is diagonal, so it is U(1). A non-abelian label symmetry over a product vacuum can therefore never be on-site. It can only be an exact symmetry of an invariant "legal" sector, which is what the constructions below use. | proved (elementary) |

The baseline is c = R − 1, bounded at fixed R, and its "labels" are positions mod n.

## 2. Native extended objects: bounds

| # | Statement | Status |
|---|---|---|
| N1 | Rigid first-order hop of an s-qubit word needs R ≥ s + 1. Telling n labels and the vacuum apart needs s ≥ ⌈log₂(n+1)⌉. At order k the effective range is ≤ (R−1)k + 1. | proved |
| N2 | **Qubit window lemma.** Take an effective term on a window Λ and two objects on disjoint regions. Its operator Schmidt rank across them is ≤ 4^{min(\|Λ∩O_x\|, \|Λ∩O_y\|)}. The SU(n) swap restricted to the labels has rank n² (connected part n² − 1), so Λ must hold at least ⌈log₂ n⌉ label-carrying qubits of each object: **R ≥ 2⌈log₂ n⌉** at first order, and **k ≥ (2⌈log₂ n⌉ − 1)/(R − 1)** for a swap generated at order k. | proved (as in signs_r4 with 16 → 4) |
| N3 | **Construction G(l,g)** (`codes.py`). A word is a marker 1 plus a label c ∈ {0,1}^l, where c ends in 1 and contains no 0^g. Words are separated by ≥ g zeros. **Hop** 0^g 1c 0^{g+1} ↔ 0^{g+1} 1c 0^g with amplitude −t (range l+2g+2). **Contact swap** 1c 0^g 1c′ ↔ 1c′ 0^g 1c with amplitude +J, plus +J on like pairs, i.e. J·P (range 2l+g+2). Decoding is local: in a legal configuration, a 1 preceded by 0^g is a marker, and a 1 followed by a codeword and then 0^g is a marker (because c ends in 1 and has no 0^g). The legal sector is therefore invariant. The label sequence changes only by contact transpositions. Legal-sector H is exactly the SU(n)-symmetric t–J-type word model. | proved (by construction) + numerical (below) |
| N4 | Range table (`codes.py`, <1 s). Best native n at range ≤ R: R=8: 2, 10: 3, 11: 4, 12: 5, 13: 7, 14: 8, 15: 13, 16: 15, **17: 24**, 18: 29, 19: 44, 21: 81, 25: 274, 30: 1490. Baseline c = R − 1. Native first wins at **R = 17**. Upper bound from N2: n ≤ 2^{⌊R/2⌋}. With g ≈ log₂ l, R = 2 log₂ n + O(log log n), which matches N2 to leading order. | proved (counts) |
| N5 | **Scaling at fixed R.** First order reaches n_max(R) ≈ 2^{R/2(1−o(1))} with t and J = O(1). Beyond that, the label exchange needs order k ≳ 2 log₂ n/(R−1) and the word hop needs order k ≳ log₂ n/(R−1). With virtual intermediates, J ∝ λ^k ∝ n^{−2 log₂(1/λ)/(R−1)}, a power law. By signs_r4 item 4 this is not by itself fatal to c. | proved (order bound), heuristic (velocity) |
| N6 | **Real-overlap (Hubbard-type) passing** with U ~ t evades the λ^k suppression only if every intermediate overlap state is protected and injectively encodes both labels. The union of two overlapping words must then hold ≥ 2 log₂ n qubits of label data, and fixed-range moves must carry one word's label data across the other's. Letter-conserving caterpillar versions fall under the T1 trace-monoid ceiling (≤ 3 passing labels). Re-encoding versions (like D below) were built only for n = 2. | open |

## 3. Literal examples

**(a) n = 2, Hubbard-type overlap, R = 6** (`ed_hub2.py`, 34 s). The objects are A = run `1`, B = run `11` and
D = run `111`; D is the overlap of A and B, with energy U. Runs are separated by ≥ 1 zero.

| Term | Pattern | Amplitude |
|---|---|---|
| A hop | `0100↔0010` | −t |
| B hop | `01100↔00110` | −t |
| AB → D | `010110↔001110` | −t_D |
| BA → D | `011010↔001110` | −s·t_D |
| D energy | `111` | +U |

Like objects have no overlap state, which acts as Pauli exclusion. AB and BA at contact share their squeezed
coordinate, so D couples to AB + s·BA, and s = −1 makes D a singlet.

| Check | Result | Status |
|---|---|---|
| Full 2^L space, L = 10, 12 open and 12, 14 ring, both signs | H hermitian; 0 legal↔illegal transitions; 0 changes of (N_A, N_B); label order changes only through D | numerical (exact, by construction) |
| Open-chain SU(2) at equal squeezed length | spec(AA, L) = spec(BB, L+2) ⊂ spec(AB, L+1) to 1e-14 (L = 10, 13). N = 3: the quartet AAA sits inside AAB, and AAB = ABB on the low levels, to 1e-14 | numerical |
| s = ±1 on open chains | Isospectral: the gauge (−1)^{inversions} maps one to the other. In 1D the "fermionic sign" on open chains is equivalent to like-label exclusion, which is what evades O1 (its label-blind-contact hypothesis fails). | proved + numerical |
| Rings | SU(2) is off by 0.1–0.2 (L ≈ 10–15) for both s. The footprints A = `10` and B = `110` differ, so the ring twist depends on the label content. Equal footprints (A = `100`, B = `110`) cost range 7. | numerical (break); heuristic (fix, not run) |
| Like/unlike, 4 objects, open, same squeezed length (L = 18/19/20), t = t_D = 1, U = 1, 2, 4 | E(AAAA) > E(AAAB) > E(AABB) (for example −6.562 > −6.654 > −6.687 at U = 1): balanced content is lowest, so not ferromagnetic | numerical |
| Overlap weight | D weight in the dilute two-object ground state (L = 15): 0.004 at U = 1, falling to 0.001 at U = 4 | numerical |

Against the baseline, R₀ = 6 (or 8 for G(2,2)) is worse than the interleaved n = 2 at R = 3 (free t₁ + t₂ hop, c = 2).

**(b) n = 2, direct swap G(2,2), R = 8** (`ed_swapn.py` part a). The full-space check at L = 12 ring and L = 13 open
gives H hermitian and 0 legal/content violations.

**(c) n = 24, G(6,3), R = 17, where native beats the baseline (c = 16)** (`ed_swapn.py`, 197 s).

| Check | Result | Status |
|---|---|---|
| Ring sectors, 2 words at L = 24, 27; 3 words at L = 36 | Every BFS-reached state is legal with the same label multiset | numerical |
| SU(n) structure, J = ±0.5 | spec(aa) = spec(bb) ⊂ spec(ab), spec(aaa) ⊂ spec(aab) ⊂ spec(abc), to ≤ 1e-13, on rings too (all footprints are equal) | numerical |
| Sign, J = +0.5 (fermionic / antiferro) | Unlike channels are lower: E0 ab = −3.528 < aa = −3.389 at L = 24; E0 abc < aab < aaa at L = 36 | numerical |
| Sign, J = −0.5 (bosonic) | All contents degenerate at the bottom (ferromagnetic multiplet), as O1 predicts | numerical |

In the legal sector this is exactly an SU(24) t–J-type model of rigid words, so c = 24 at incommensurate filling and
0 < J ≪ t **[heuristic: recalled SU(n) t–J, signs_r4 item 4]**. No c was measured here.

## Caveats

* The literal H also acts on illegal configurations. No penalty was added, and whether the legal sector holds the
  global ground state at a given filling was not checked. A penalty on illegal windows (range ≤ R) is the obvious
  fix; compare the gapper theorem in qubit_range_shrink.
* The R values are upper bounds for these designs. Exhaustive minimality (for example n = 2 at R ≤ 5 natively) was not
  searched.
* Everything here is bounded at fixed R. Unbounded c at fixed R needs N5/N6 at growing order with exact protection,
  which is not achieved.

Files: `qchain.py` (pattern-term engine), `codes.py`, `ed_hub2.py` (+`.log`), `ed_swapn.py` (+`.log`).
