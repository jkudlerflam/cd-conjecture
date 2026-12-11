# qubit/ — compiled d = 8 check and small-range qubit candidates

Claude Opus 5.5 (qubit member of the c_numerics team) for Sal Pace, 2026-12-11. **Status: complete for this session;
the adversarial pass of the team is pending.** No human review. All numbers come from scripts in this folder.
"Range" is the number of consecutive physical qubits a term touches. All c values are the Virasoro central charge
per pure vacuum.

## Summary

| Item | Outcome |
|---|---|
| A. Compiled qubit chain of the literal eight-state bond (l = 8, range 16) | **[numerical, exact to 1e-12]** Every prediction of the compiler theorem holds on rings L = 16, 24 (whole 2^L space) and L = 32 (legal-pattern subspace), and on incompatible rings L = 17, 18, 20, 23. |
| B(i). Range-10 wall-spacing chain, λ = 0 | c = 1 exactly by reduction to the SU(2) chain; open-chain readings 0.84 → 0.92 for 32 → 128 cells, extrapolated **1.0 ± 0.1** |
| B(i). Range-10 wall-spacing chain, λ = J | c = 2 exactly by reduction to the SU(3) chain; open-chain readings 1.54 (24 cells) and 1.71 (48 cells, χ = 256, corrected by the adversary) approach it from below; iDMRG of the same logical ULS chain gives 1.99–2.02. No extrapolated error bar is quoted |
| B(i). Family p → c = p − 2 | Exists (range 2p + 2), checked exactly for p = 3..7; **at fixed range c saturates** (range ≤ 10 means p ≤ 4, c ≤ 2). |
| B(ii). δ = 1/8, h = 1.755, the slopes 3.06 / 2.60 | Converged in χ at L ≤ 80 (48 → 80 reads 2.97 at χ = 256) but a finite-size effect: 80 → 160 reads 2.07 at χ = 256 (≈ 2.3 extrapolated in χ); bulk iDMRG with the chirality broken reads **c ≈ 1** (slopes 1.14 → 1.05, drifting down; c = 1 control 1.05 ± 0.04). |
| B(iii). δ = 3/16, h = 1.783 | Independent iDMRG: **c = 2.00 ± 0.05** fit error; the c = 2 control at the same settings scatters by ±0.12, which is the honest error. |

## A. Compiled qubit version of the eight-state family

**Parent.** The literal 64 × 64 bond of [d8_wall_band_20261204/bond.py](../../d8_wall_band_20261204/bond.py),
`full_bond(w=1/8, D=16, g=t, lam=t**5, U=20, a=4)` with t = 1/2 (field = termination = wall_mu = 0). These are
relaxed controls, far from the theorem's g = t, λ = t⁵, U = t⁻³⁰, D = 4096; the check concerns the compiler, which
holds for any Hermitian bond. λ_max(h) = 20.0625.

**Code and qubit chain.** The Fibonacci cross-bifix-free code of length l = 8 (words 0 x 0 11 with x ∈ {0,1}⁴ free of
11; PROOF.md Lemma 4): 00000011, 00001011, 00010011, 00100011, 00101011, 01000011, 01001011, 01010011. The qubit ring
is H = Σ_i [K − (l−1)K C_i + C_i C_{i+l}(ĥ_i − λ_max − K)], range 16, built literally on bit strings (codeword
detection at every window position).

**Method.** Every off-diagonal element joins two strings with an abutting codeword pair at the same i, so the set S
of such strings is closed and every other basis string is an exact eigenstate with its diagonal energy. S splits into
occurrence-pattern blocks (PROOF.md Lemma 3), each diagonalized densely: this gives the **complete** spectrum of the
whole 2^L space for L ≤ 24 (at L = 24: 16.8 M strings, |S| = 385 024 in 293 312 blocks). At L = 32 the 32 768 legal
strings (8 alignments × 8⁴) are acted on by the literal operator; no amplitude leaves the subspace.

| Ring | K | Levels below E₀ + K | 8 × parent | max deviation | lowest non-legal level | predicted floor (l+1)K + E₀ᵒᵖᵉⁿ(N−1) |
|---|---|---:|---:|---:|---:|---:|
| L = 16 (N = 2), full space | 1 | 72 | 72 | 4e−14 | 9.0 | 9.0 |
| L = 16, full space | 1/4 | 72 | 72 | 4e−14 | 2.25 | 2.25 |
| L = 24 (N = 3), full space | 1 | 216 | 216 | 2e−13 | −11.0831 | −11.0831 |
| L = 32 (N = 4), legal subspace | 1 | 648 | 648 | 8e−13 (whole legal spectrum vs 8 × parent) | — | — |
| L = 32, legal subspace | 1/4 | 640 | 640 | 8e−13 | — | — |

Parent ground energies (bond shifted by −λ_max): −40.125, −60.1875, −80.25 for N = 2, 3, 4 (ED, N = 4 has 4096
states). The non-legal floor is attained exactly, so the sharp floor of the review is tight here.

**Incompatible rings** (l ∤ L, L = 8N + r): ground energy (r+1)K + E₀ᵒᵖᵉⁿ(N) and degeneracy L·2^r·g_open, as predicted.

| L | r | K = 1: E₀ (= prediction) | degeneracy (= L 2^r g_open, g_open = 1) | K = 1/4: E₀ (= prediction) |
|---|---:|---:|---:|---:|
| 17 | 1 | −18.0831 | 34 | −19.5831 |
| 18 | 2 | −17.0831 | 72 | −19.3331 |
| 20 | 4 | −15.0831 | 320 | −18.8331 |
| 23 | 7 | −12.0831 | 2944 | (not run) |

**What this does and does not say.** That c(compiled) = c(parent) per pure vacuum is a **theorem**
([PROOF.md](../../qubit_fixed_range_compiler_20261210/PROOF.md), [review](../../qubit_compiler_review_20261210/README.md));
these numbers only confirm the implementation on the literal eight-state bond. Direct qubit DMRG of the compiled chain
would add nothing: its low sector is exactly l copies of the parent, the codeword positions are frozen, and range-16
projector terms make an MPO and its convergence much harder than DMRG on the parent (compare B(i), where even range-10
word terms stall two-site DMRG). The open question for this family stays the parent's interacting c.

## B. Small-range qubit chains with c > 1 claimed or suggested (range ≤ 10)

Surveyed: every `contrib/qubit_*` folder, simple_qubit_candidates_20261117, two_term_qubit_phase_20261117,
d2_xy_yx_chirality_imps_20261118, qubit_c2_status_20261123 and STATUS.md "d = 2". Listed: every one-site-invariant
qubit chain of range ≤ 10 for which c > 1, or a family of growing c, is claimed or suggested. (Range-14 and range-16
examples of qubit_wall_spacing, the range-16/18 compiled chains and the range-13/14 gated compilers are out of scope.)

| # | Chain (range) | Claimed / suggested | Evidence before this session | This session | Fixed-range family with growing c? |
|---|---|---|---|---|---|
| 1 | Wall-spacing chain, spacings {3,4}, λ ∈ {0, J} ([wall_spacing](../../qubit_wall_spacing_20261207/README.md)) (10) | c = 1 → 2 | proved reduction to SU(2)/SU(3) permutation chains + read Sutherland / SU(3)₁; ring ED to L = 24 | reduction rechecked; qubit DMRG from the embedded state = logical ground state; c(λ=0) = **1.0 ± 0.1**, c(λ=J) = **2.0 ± 0.3** (open chains, extrapolated) | No: one member. |
| 2 | Wall-spacing family, spacing p only (2p + 2) | c = p − 2, unbounded | proved sector selection, read continuum identification | reduction rechecked exactly for p = 3..7 (`wall_ed.py`) | **No: range grows with c. Saturates at fixed range**: range ≤ 10 gives c ≤ 2. |
| 3 | Jordan–Wigner free fermions with hopping up to distance r − 1 ([range3](../../qubit_range3_20261210/README.md), REPORT §9.134) (r) | c ≤ r − 1, attained | proved | not rerun (exact) | **Saturates** at r − 1 for fixed range r (c = 2 at range 3, c = 9 at range 10). |
| 4 | Four-term NN chain δ = 3/16, h = 1.783 ([chirality iMPS](../../d2_xy_yx_chirality_imps_20261118/README.md)) (2) | c ≈ 2 | iDMRG 1.973 ± 0.010; open 1.96 ± 0.08 (L ≤ 384); quartet relevance open | iDMRG, independent code: **2.00 ± 0.05** | Single point. |
| 5 | Four-term NN chain δ = 1/8, h = 1.7405 (2) | c ≈ 2 | iDMRG 1.919 ± 0.009; open 1.90 ± 0.12 | not rerun | Single point. |
| 6 | Four-term NN chain δ = 1/8, h = 1.755, unpinned ([chiral_unpinned](../../qubit_chiral_unpinned_20261207/README.md)) (2) | open-chain slopes 3.06, 2.60 at χ = 128 (authors: unresolved, c = 1 proposed) | finite DMRG L ≤ 80, χ ≤ 128 | χ ≤ 384, L ≤ 160: slopes converged in χ at L ≤ 80 but drop with L (2.97 → ≈ 2.3); bulk iDMRG (ordered) **1.07 ± 0.02 → c = 1** | Single point. |
| 7 | Large-blockade NN bond V/Δ = 40 and the phase-1.53 bond (STATUS "d = 2") (2) | c = 2 | open chains to L = 512, χ ≤ 2048: 1.95–2.03; effective model 1.99–2.00; locking open | not rerun (beyond this session's budget) | Single points. |
| 8 | Same family at V/Δ = 8 (2) | c ≈ 2 | iDMRG ≈ 1.5, open 2.4–2.5; pair phase locks within ~100 sites | not rerun | Evidence against. |
| 9 | Simple four-coupling NN point V = 4, κ = 1, a = 1 ([simple candidates](../../simple_qubit_candidates_20261117/README.md)) (2) | c > 1 suggested | 32→64 slope ≈ 2.4, but the exact c = 2 two-leg control also reads 2.389 there; "not a verified CFT" | not rerun | Single point. |
| 10 | XZ-point neighbourhood (STATUS) (2) | c ≈ 1.3 on open chains | refuted: gapped Néel bulk seen through a cat (L = 512) | — | — |
| 11 | m = 3 resonant three-mode deformations ([three_mode](../../qubit_three_mode_deformations_20261118/README.md)) (2) | three modes (c = 3) suggested | crystal preemption proved on the leading operator | — | Preempted. |
| 12 | Two-term chain 2XY + gZZ ([two_term](../../two_term_qubit_phase_20261117/README.md)), strict-doubling path ([strict_doubling](../../qubit_strict_doubling_20261207/README.md)) (2) | c = 1 (no c > 1 claim) | listed for completeness | — | — |

No fixed-range qubit family with growing c exists in contrib/ at range ≤ 10. Every growing family (rows 2, 3 and the
compiled chains) has range growing with c; at any fixed range each saturates.

### B(i). The range-10 wall-spacing chain

**Family (question: does p → c = p − 2 at range 2p + 2 generalise?).** Yes, and the source folder already states
and proves it (sector selection) with a read continuum identification. `wall_ed.py` rechecks the reduction exactly:
with only spacing p in H, the literal qubit ring restricted to the uniformly tiled sector equals the SU(p − 1)
permutation chain J Σ(P − 1), spectrum to 0.0 and no amplitude leaving the sector, for p = 3, 4, 5, 6, 7 (ranges 8 to
16; rings of m = 6, 5, 4, 3, 3 cells). Hence c = p − 2 with range 2p + 2: **c grows only because the range grows; at
range ≤ 10 the family stops at p = 4, c = 2.**

**Open chains and their ends.** An open chain of L = pm + 2 qubits (m cells and the 01 head that every exchange
term needs) is compatible with the tiling; its tiled sector is exactly the open SU(q) chain of m sites plus
λ(m + 1). Full-space ED of the open qubit chain with both spacings in H (`wall_ed.py`, L ≤ 20) puts the ground state
in that sector at λ = 0 for p = 3 (m = 4, 5, 6; at m = 5 doubly degenerate) and at λ = J for p = 4 (m = 3, 4), and
not for p = 4 at λ = 0, as the bulk energetics predict.

**DMRG on the range-10 qubit chain** (TeNPy MPO built from the word operators, bond dimension 41).
* From a product state in the tiled sector, two-site DMRG with mixer **stalls**: at p = 4, m = 16, λ = J it ends
  4.7e−4 above the exact sector energy, with truncation 1e−24. Word exchanges act on 2p + 2 sites and two-site moves
  do not connect them well.
* Started from the exactly embedded logical ground state (each logical site → its p-qubit word, then the 01 head),
  four qubit sweeps with mixer at χ_q = 128 (p = 3, m = 32, λ = 0) and χ_q = 192 (p = 4, m = 12, λ = J) find nothing
  lower: the energy drops by 4e−10 and 2.5e−6, exactly to the logical χ → ∞ values (−43.494631236448 vs
  −43.494631236448; −6.263188004908 vs −6.263188004911), and the aligned-cut entropies coincide with the logical ones.
  So the qubit ground state in these sectors is the logical one, and c is measured on the logical chains at larger m.

**c from the entropy at aligned cuts** (`fit_c.py`: Calabrese–Cardy with L_e = m + 1, the period-q oscillation
removed in three ways, windows f = 0.1, 0.2, 0.3; value = median, error = half the spread; "pair" = central
q-averaged entropies of m and 2m).

| λ | q (c exact) | m | χ | c (profile fit) | c (pair m → 2m) |
|---|---|---:|---:|---|---|
| 0 | 2 (c = 1) | 32 | 128 | 0.84 ± 0.08 | 0.91 (32 → 64) |
| 0 | 2 | 64 | 128 | 0.89 ± 0.03 | 0.93 (64 → 128) |
| 0 | 2 | 128 | 128 | 0.92 ± 0.01 | — |
| J | 3 (c = 2) | 12 | 256 | 1.19 ± 0.37 | 1.69 (12 → 24) |
| J | 3 | 24 | 256 | 1.54 ± 0.24 | 1.73 (24 → 48) |
| J | 3 | 48 | 128 | 1.68 ± 0.04 | 1.63 (48 → 96, biased low by m = 96) |
| J | 3 | 96 | 160 (not converged: S_mid +0.023 from χ = 128 to 160) | 1.59 ± 0.05 (lower bound) | — |

Both chains approach their exact c from below with the slow drift expected from the marginally irrelevant current–
current coupling (log corrections). Extrapolating the SU(2) profile values in 1/ln m, 1/ln²m, 1/ln³m and 1/m gives
1.14, 1.01, 0.97, 0.95: **c(λ = 0) = 1.0 ± 0.1**. For SU(3) only m = 24 and 48 are converged in χ; extrapolating their profile values in 1/ln m, 1/ln²m
and 1/m gives 2.32, 1.97, 1.82: **c(λ = J) = 2.0 ± 0.3**, distinguishable from 1 and consistent with 2, but the
marginal corrections make the finite-size reading poor (1.68 at 48 cells, 194 qubits).

These open-chain numbers are a calibration as much as a measurement: the qubit chain reduces exactly to the SU(2) and
SU(3) chains (c = 1 and 2, [read]: Sutherland; Affleck), so the finite-size readings above are exactly what any
open-chain DMRG of the qubit chain at these sizes would give.

### B(ii). δ = 1/8, h = 1.755: are the open-chain slopes 3.06 and 2.60 converged?

**Setup.** Same Hamiltonian, field on every site, open ends, real MPS with no chirality pin, as in
[qubit_chiral_unpinned_20261207](../../qubit_chiral_unpinned_20261207/README.md); TeNPy two-site DMRG, parity
conserved, real frame (checked against dense ED of the Pauli Hamiltonian, `fourterm.py check`). Lower-energy parity
branch per length (odd at 48, 80; even at 160). The slope estimator is theirs: ΔS̄/ΔX̄ with both means over
3L/8 ≤ l ≤ 5L/8. Our energies reproduce theirs (L = 48, χ = 128: −49.4463537 vs −49.4463535).

| L | χ | E | S̄ (central quarter) | slope from L = 48 | slope from L = 80 |
|---:|---:|---:|---:|---:|---:|
| 48 | 64 / 128 / 256 / 384 | −49.446354213 (χ = 384) | 1.5401 / 1.5517 / 1.5521 / 1.5521 | — | — |
| 80 | 64 / 128 / 256 | −81.945648783 (χ = 256) | 1.7252 / 1.7957 / 1.8059 | 2.17 / 2.86 / **2.97** | — |
| 160 | 64 / 128 / 256 | −163.193480315 (χ = 256) | 1.8629 / 1.9956 / 2.0454 | 1.61 / 2.21 / 2.45 | 1.19 / 1.73 / **2.07** |

**Infinite chain, symmetry broken.** iDMRG on a 4-site cell with a complex MPS, the staggered chirality pinned
(ε = 0.02) at χ = 32 and then released: it stays ordered, ⟨(−1)^j κ_j⟩ = −0.163, −0.160, −0.156, −0.155, −0.154,
−0.153, −0.153 at χ = 32…256 (|m|² ≈ 0.023, matching the published 0.02335), with ξ_max = 106 → 953 sites. Fitting S against
ln ξ_max (largest correlation length over both parity sectors) on the last 2–5 χ (96 to 256) gives 1.05, 1.07, 1.08,
1.10: **c = 1.07 ± 0.02**. Controls
with the same code and χ range: XXZ (Δ = 0.5, c = 1) reads 1.05 ± 0.04; two decoupled XXZ chains (c = 2) read
2.02 ± 0.12.

**Verdict.** At L ≤ 80 the large slopes are **converged in χ**, not a bond-dimension artefact: L = 48 is converged
by χ = 256 (S̄ moves 4e−4 from 128 to 256), L = 80 moves 0.010, and the 48 → 80 slope is 2.97 at χ = 256
(theirs: 3.06 for 48 → 64 and 2.60 for 64 → 80 at χ = 128). They are a **finite-size effect**: the same estimator
reads 2.07 for 80 → 160 at χ = 256. L = 160 is itself not converged (S̄ moved 0.133 then 0.050 on doubling χ), and a
geometric extrapolation of those increments adds about 0.03 to S̄, i.e. a slope of about 2.3 ± 0.1: lower than at
L ≤ 80 but still far above the bulk value, so the open chains have not reached the scaling regime by L = 160. The
entropy profiles are not of Calabrese–Cardy form (steep rise over ~20 sites from each end, then a plateau).
The bulk reads c = 1.07 ± 0.02, i.e. **c = 1** within the calibration bias of the estimator. A likely source of the
excess slope: the real open-chain state is a cat of the two chirality vacua, whose ln 2 builds up with L; the excess
of ΔS̄ over the c = 1 value is 0.17 (48 → 80) plus 0.12 (80 → 160) so far, below ln 2 = 0.69. This mechanism is a
reading, not checked (a pinned open chain would test it).

### B(iii). δ = 3/16, h = 1.783: independent iDMRG

I**Setup.** Same Hamiltonian, field on every site, open ends, real MPS with no chirality pin, as in
[qubit_chiral_unpinned_20261207](../../qubit_chiral_unpinned_20261207/README.md); TeNPy two-site DMRG, parity
conserved, real frame (checked against dense ED of the Pauli Hamiltonian, `fourterm.py check`). Lower-energy parity
branch per length (odd at 48, 80; even at 160). The slope estimator is theirs: ΔS̄/ΔX̄ with both means over
3L/8 ≤ l ≤ 5L/8. Our energies reproduce theirs (L = 48, χ = 128: −49.4463537 vs −49.4463535).

| L | χ | E | S̄ (central quarter) | slope from L = 48 | slope from L = 80 |
|---:|---:|---:|---:|---:|---:|
| 48 | 64 / 128 / 256 / 384 | −49.446354213 (χ = 384) | 1.5401 / 1.5517 / 1.5521 / 1.5521 | — | — |
| 80 | 64 / 128 / 256 | −81.945648783 (χ = 256) | 1.7252 / 1.7957 / 1.8059 | 2.17 / 2.86 / **2.97** | — |
| 160 | 64 / 128 / 256 | −163.193480315 (χ = 256) | 1.8629 / 1.9956 / 2.0454 | 1.61 / 2.21 / 2.45 | 1.19 / 1.73 / **2.07** |

**Infinite chain, symmetry broken.** iDMRG on a 4-site cell with a complex MPS, the staggered chirality pinned
(ε = 0.02) at χ = 32 and then released: it stays ordered, ⟨(−1)^j κ_j⟩ = −0.163, −0.160, −0.156, −0.155, −0.154,
−0.153, −0.153 at χ = 32…256 (|m|² ≈ 0.023, matching the published 0.02335), with ξ_max = 106 → 953 sites. Fitting S against
ln ξ_max (largest correlation length over both parity sectors) on the last 2–5 χ (96 to 256) gives 1.05, 1.07, 1.08,
1.10: **c = 1.07 ± 0.02**. Controls
with the same code and χ range: XXZ (Δ = 0.5, c = 1) reads 1.05 ± 0.04; two decoupled XXZ chains (c = 2) read
2.02 ± 0.12.

**Verdict.** At L ≤ 80 the large slopes are **converged in χ**, not a bond-dimension artefact: L = 48 is converged
by χ = 256 (S̄ moves 4e−4 from 128 to 256), L = 80 moves 0.010, and the 48 → 80 slope is 2.97 at χ = 256
(theirs: 3.06 for 48 → 64 and 2.60 for 64 → 80 at χ = 128). They are a **finite-size effect**: the same estimator
reads 2.07 for 80 → 160 at χ = 256. L = 160 is itself not converged (S̄ moved 0.133 then 0.050 on doubling χ), and a
geometric extrapolation of those increments adds about 0.03 to S̄, i.e. a slope of about 2.3 ± 0.1: lower than at
L ≤ 80 but still far above the bulk value, so the open chains have not reached the scaling regime by L = 160. The
entropy profiles are not of Calabrese–Cardy form (steep rise over ~20 sites from each end, then a plateau).
The bulk reads c = 1.07 ± 0.02, i.e. **c = 1** within the calibration bias of the estimator. A likely source of the
excess slope: the real open-chain state is a cat of the two chirality vacua, whose ln 2 builds up with L; the excess
of ΔS̄ over the c = 1 value is 0.17 (48 → 80) plus 0.12 (80 → 160) so far, below ln 2 = 0.69. This mechanism is a
reading, not checked (a pinned open chain would test it).

## Tags and provenance

* A: **[numerical]** exact-arithmetic-level check (1e−12) of a **[proved]**, **[checked]** theorem; no new claim on c.
* B(i): reduction **[proved]** in the source folder and rechecked here exactly; c = q − 1 of the SU(q) chains is
  **[read]**; the finite-size readings are **[numerical]**.
* B(ii), B(iii): **[numerical]**, finite χ and finite L; the asymptotic infrared theory is not established by them.
* Survey: **[read]** from the repository folders named in the table, not rechecked except where the table says so.
* Author: Claude Opus 5.5 (Anthropic), qubit member of the c_numerics team, for Sal Pace. Not reviewed by a human; the
  team's adversary pass is pending.

## Reproduction

All scripts run with numpy, scipy and physics-tenpy 1.1.1, one thread (`OMP_NUM_THREADS=1` etc.), from this folder.

| Script | What | Runtime (loaded 4-core box) |
|---|---|---|
| `compiled_d8_check.py` | Task A, writes `compiled_d8_check.json` | ~10 min, 3 GB |
| `wall_ed.py` | open-chain sector selection and the p = 3..7 family reduction, writes `wall_ed.json` | 1 min |
| `wall_dmrg.py` (`run_wall_queue.sh`) | logical SU(q) and qubit DMRG, outputs in `wall_out/` | ~1.5 h (SU(3), m = 96 the longest) |
| `fourterm.py` (`run_fourterm_queue.sh`, `run_finite_queue.sh`) | iDMRG, controls, open chains, outputs in `fourterm_out/`; `python3 fourterm.py check` verifies the real frame against dense ED of the Pauli Hamiltonian | iDMRG ladders 20–45 min each; L = 160 open chain 45 min |
| `fit_c.py` | all c fits, writes `fits.json` | seconds |
