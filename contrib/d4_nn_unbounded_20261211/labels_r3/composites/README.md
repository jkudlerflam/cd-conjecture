# labels_r3/composites: labels as internal states of composite objects

Status: FINAL (2026-12-11). Adversary objections CO1–CO3 (../adversary/ATTACK.md) are applied. Claude Opus 5.5 for Sal Pace, 2026-12-11. Nothing here has had human review.
Tags: [proved] = argument given here; [numerical] = finite computation, script named; [heuristic] = not controlled;
[read] = from a cited source, not re-derived.

## Verdict

**No d = 4 NN family with growing c was found among composite-object constructions.** The work gives three structural
results that explain the failure, and one positive ingredient. Labels that are the internal multiplet of a composite
are protected and carried along cheaply: an on-site symmetry plus Schur's lemma makes single-object motion exactly
label-blind (C1). The like/unlike balance is not automatic, though. Two composites read each other's labels through
contact processes, and these give only low-degree polynomials in S_A·S_B (C2). The SU(n) swap, which is what gives
c = n − 1, needs degree n − 1. The one mechanism that produces the swap structure for free is passing through a
Pauli-restricted overlap state (C3). It keeps the like-label channels exactly unlifted, so requirement (2′) holds by
construction, and for n = 3, 4 it lands in the SU(n)_1 phase. But at d = 4 the overlap of composites made of
spin-½ or spin-1 constituents does not have the right channel content (C3b). With spin-blind constituents the
outcome is forced in both cases (C4): bosonic constituents give big multiplets that are ferromagnetic, and fermionic
ones give small multiplets.

| # | Statement | Status |
|---|---|---|
| C1 | **Schur transport.** If the bond commutes with an on-site symmetry G and a composite's internal ground space is an irreducible G-multiplet V_λ, every G-invariant effective one-object operator (hop, dispersion, mass) is (orbital part) ⊗ 1_{V_λ}. Single-object motion is exactly label-blind, and the labels are protected by G. | proved |
| C2 | **Contact degree.** For G = SU(2): an effective two-composite operator built from processes that touch at most m constituent sites of each composite, with on-site spins ≤ s₀ (s₀ ≤ 3/2 at d = 4), restricted to V_S ⊗ V_S, is a polynomial of degree ≤ min(2s₀m, 2S) in X = S_A·S_B. The precise statement is about tensor rank: the resolvent is SU(2)_A × SU(2)_B invariant, so after j applications of one contact bond each side carries tensor rank ≤ 2s₀j (adversary CO1, checked exactly with the full resolvent). The SU(2S+1) swap P has degree exactly 2S. So swap-type label exchange from contacts needs order j ≥ 2S/(2s₀) = (n−1)/(2s₀) ≥ (n−1)/3. ED check: degree-2s₀j fits are exact to the size of the next order (table below). | proved + numerical |
| C2′ | Correction to a common reading (also in obstruction evasion 4): SU(2) symmetry does **not** bound c. The SU(2S+1) Sutherland chain is an SU(2)-invariant spin-S chain with c = 2S. The bound comes from the degree, not from the symmetry. The Takhtajan–Babujian value 3S/(S+1) belongs to the degree-2S *integrable SU(2)* point, not to all SU(2) chains. | proved (P ∈ span{Π_J}) |
| C3 | **Pauli-channel label chains.** If composites pass each other through an overlap state that exists only in exchange-antisymmetric channels A = {J : 2S − J odd} (as for fermions on one site), the second-order label chain is H = −Σ_{J∈A} w_J Π_J. The like-label (fully symmetric) channels are never lowered, so (2′) holds, and exchange and diagonal label energies come from the same terms, so (2) holds. Equal w_J gives exactly (w/2)(P − 1) (SU(n), c = n − 1). n = 3: A = {1}, so the chain is SU(3) with no tuning. n = 4: A = {0, 2}, the Sp(4) line; c = 3 for w₀ ≤ w₂, matching sibling W3 (iDMRG + adversary ring ED: c = 3.05, 3.00, 3.01). n = 5 (an effective d = 5 label chain, not a d = 4 model; adversary CO3): FES gives c ≈ 4.1 at w₁/w₃ = ½, so the phase appears to be SU(5)_1 on the w₁ < w₃ side. | structure proved; n = 4 numerical (sibling); n = 5 numerical, preliminary (small χ) |
| C3b | **Constituent Pauli ≠ composite Pauli.** Composites of k spin-½ fermions with S = k/2 (ferromagnetic) that fully overlap on k sites form ↑↓ on every site, which is a spin singlet. The overlap state therefore couples only to J = 0, so w_J = 0 for J ≠ 0 and the chain is −wΠ₀, the Temperley–Lieb point. That point is gapped and dimerised for n ≥ 3 [read: Barber–Batchelor, Klümper]. Partial overlaps add other J with amplitudes that depend on the channel, which puts the chain back under C2. | proved (full overlap); heuristic (partial) |
| C4 | **Spin-blind constituents: a dichotomy.** (a) Bosonic or otherwise sign-free constituents: the Eisenberg–Lieb theorem makes clusters maximal-spin (S = k/2, so labels do grow), but the same Perron–Frobenius argument (obstruction O1) puts every two-composite ground state in the like (J = 2S) channel, so (2′) fails. (b) Fermions with NN hopping and spin-independent interactions in 1D (Hubbard U, V included): by Lieb–Mattis, E(S) increases with S, so clusters carry S ≤ ½ and the labels do not grow. (c) Spin-dependent ferromagnetic binding: touching composites are one bigger ferromagnetic cluster, so the like channel is lowest. Literal check with candidates/r3_comp_spin1_channels.py (ferro choice, open chain L = 8): the ground state has maximal spin for N = 1..4 at V/t = 0.5, 2, 4. | (a), (b) read + proved application; (c) numerical |
| C5 | **Size selection.** A label count that grows with composite size k needs the k-cluster to be the dilute minimiser of e_k = E_k/k at a finite, coupling-tuned k (sibling S1). Classical d = 4 faces leave run lengths free (nogo A2). The ferro clusters here merge: e_N = −1.88, −2.47, −2.88, −3.14 for N = 1..4 at V = 4t, decreasing in N (collapse). No size-selecting mechanism was found. | numerical (literal bond); general statement heuristic |

### C2 checks (`effmodel_contact_degree.py`)

Two ferromagnetic clusters of k spin-s₀ sites (−K Π_{2s₀} inside each), coupled by λ·Σ_J e_J Π_J (random e_J,
which for s₀ = 3/2 is the most general SU(2)-invariant d = 4 bond) on one bond. Exact E_J(λ) at λ/K = 0.005 to 0.04,
J = 0..2S. Then a polynomial fit in X_J of the λ¹ and λ² coefficients. The table gives the relative max residual
of the best fit at degree D − 1 and at the lemma degree D:

| s₀, k, S | λ¹: D, res(D−1), res(D) | λ²: D, res(D−1), res(D) | residual of P at degree 2S−1 (least squares) |
|---|---|---|---|
| 1, 3, 3 | 2, 0.39, 1e−9 | 4, 0.074, 2e−7 | 1.32 |
| 1, 4, 4 | 2, 0.37, 6e−9 | 4, 0.079, 1e−6 | 1.32 |
| 3/2, 3, 9/2 | 3, 0.010, 8e−8 | 6, 2e−4, 3e−6 | 1.35 |

The λ² residuals at degree D are the size of the λ³ contamination of the finite-difference fit. They shrink with
λ, as expected.

### C3 numerics (`effmodel_pauli_channels.py`, `fes_pauli.py`)

Family H = −Σ_{J∈A} w_J Π_J, with r = w_low/w_high the ratio of the two antisymmetric-channel weights (r = 1 is
SU(n)). All of these are **label chains**, i.e. phenomenological models. The n = 5 chain has a 5-state site and is not
a d = 4 model (CO3).

* n = 4 (S = 3/2, r = w₀/w₂): ring ED at L = 8 gives c_chord = 3.86, 3.83, 3.76, 3.74 for r = 0, ¼, ¾, 1
  (SU(4) calibration 3.74 at this L), then 4.29 at r = 1.5 and 1.92, 1.85, 1.85 at r = 2, 4, 10. That is a drop to a
  low-c phase, consistent with dimerisation once the singlet dominates [numerical, heuristic reading]. The r ≤ 1 side
  is the sibling's Sp(4) line W3, where c = 3 is established by iDMRG FES and adversary ring ED.
* n = 5 (S = 2, r = w₁/w₃), iDMRG FES with Sz conservation, cell 5, χ = 16–48:
  r = 1 (SU(5)): c_fit = 3.61 (slopes 3.75, 2.78, 4.83; noisy calibration); r = ½: c_fit = 4.14 (slopes 4.07, 4.25,
  4.10); r = 0: c_fit = 6.4 with ξ ≤ 2.3, not converged and not interpretable. The r = 2 run did not finish in 20 min.
  Ring ED at L = 10 (k ∈ {0, 2, 4, 5}): for r = ½ the low levels sit at k = 2π/5·{1, 2}, as at SU(5). For r = 1.5 and 2
  the k = π levels come down, and at r = 4 the ground state moves to k = π (c_chord 2.86): a dimerised side, as for
  n = 4 [numerical, L = 10 only].
* Reading [heuristic]: the Pauli family has a one-sided SU(n)_1 basin (weight on the lower antisymmetric channel ≤
  weight on the top one) for n = 4 and, preliminarily, n = 5. This is a positive statement about the effective label
  model only. Which microscopic d = 4 composites realise it is the open question, and C3b blocks the natural
  candidates.

### C3c: why point-like Pauli overlap stops at n = 2 at d = 4 [proved]

An on-site overlap state for n-label point objects with Pauli structure needs 1 + n + n(n−1)/2 site states (vacancy,
the labels, Λ²): ≤ 4 forces n ≤ 2 (the Hubbard site; adversary OB1 calls this hard like-label exclusion). Without an
on-site overlap state, n ≤ 3 (0 ⊕ spin-1, `r3_comp_spin1_channels.py`, c = 3, no passing). Extended overlaps inherit
the constituents' channel content (C3b).

## Requirements, by construction

| Construction | (1) protected growing set | (2) exchange ~ diagonal | (2′) like not preferred | (3) no locking | family / hierarchy |
|---|---|---|---|---|---|
| SU(2) multiplet composites, contact only (C1, C2) | multiplet: yes; size: no (C5) | yes, but only low-degree (SU(2), not SU(n)) | depends on low-degree couplings | generic spin-S chains: Haldane gap or c ≤ ~3 [heuristic] | none |
| Pauli-overlap passing (C3) | n ≤ 3 at d = 4 for point objects (one site holds 0 ⊕ 1); composites fail C3b | yes [proved] | yes [proved] | n = 3, 4: c = n − 1 in a basin [numerical]; n = 5 label chain likewise (preliminary, d = 5 effective) | no family at d = 4 |
| Spin-blind bosonic constituents (C4a) | yes (S = k/2), size not selected | yes | **no** [proved] | — | — |
| Spin-blind fermionic constituents (C4b) | **no** (S ≤ ½) [read] | — | — | — | — |
| Ferro-bound fermionic composites (C4c) | multiplet yes, size no (merge) | yes | **no** [numerical] | — | — |

## Files

* `spinS.py`: spin-S operators, channel projectors, swap; self-test `python3 spinS.py`.
* `effmodel_contact_degree.py s0 k`: C2 check; `data_contact_*.json`.
* `effmodel_pauli_channels.py S L r...` (env KS = momentum list): ring ED of the C3 family; logs `log_pauli_*`.
* `fes_pauli.py S r chis`: iDMRG FES of the C3 family (Sz-conserving, cell 2S+1); `data_fes_*.json`, `log_fes_*`.
* `effmodel_ferro_clusters.py L Nmax V t`: C4c/C5 check on the literal bond; `data_ferro_*.json`.
* Literal bond: [../../candidates/r3_comp_spin1_channels.py](../../candidates/r3_comp_spin1_channels.py).
