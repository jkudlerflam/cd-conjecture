Status: FINAL

# overlap_r6/manybody — soft-rod SU(n) label liquids, label velocity, PR8 tolerance

Status: FINAL (2026-12-11). Claims tagged [numerical]/[proved]/[heuristic]/[recalled]; no human review yet.

Claude Opus 5.5 for Sal Pace, 2026-12-11. Many-body study of extended label-carrying objects (rods of length s)
whose overlaps cost O(t) and which pass with a fermionic sign. Effective model (`rods.py`): SU(n) fermions, the
left end of a rod hops with −t (label-blind), two rods at separation r < s pay V(r) = U (flat step; r = 0 = full
overlap, unlike labels only). Passing = r going through 0, so labels move only by crossing the overlap barrier.
Caveat (adversary MB1, accepted): the rigid rod hop is not a d = 4 NN process for s > 1; this model calibrates
mechanisms and estimators, it is not itself a d = 4 chain.

## 0. Bottom line (see §§1–4 for evidence and tags)

1. **Label-blind (SU(n)) soft rods are a gapless mixed label liquid in every regime tested** (n = 2: s = 1–3,
   U/t = 0.25–32; n = 3: s = 1), with entanglement readings equal to the SU(n) t-J calibration at the same size, and
   insensitive to the label/charge velocity ratio over three decades. Known exception [recalled g-ology + heuristic]:
   at weak coupling a label gap opens where the Fourier transform of the step, V̂(2k_F) = U sin((2s−1)k_F)/sin(k_F),
   is negative (k_F = πρ/n per species), §1d.
2. **Label velocity.** Two regimes, set by the two-body transmission through the overlap barrier:
   over the barrier (U ≲ 4t(1 − cos k_F)) labels pass freely, |T|² ≈ 1 independent of s, v_label = O(v_F);
   under the barrier v_label ∝ J_label ≈ (1–3.4)·tδ/2 with δ(s,U) = a_odd − a_even ∝ e^{−2κs}, cosh κ = 1 + U/4t.
3. **PR8 tolerance** (labels exactly conserved, global ground state over all contents, linear spread Δε of n
   self-energies): Δε_c ≈ 2.25 (πρ)² t / n² over the barrier (exact free-fermion asymptotics) and
   Δε_c ≈ (16–18/n²)·J_s under the barrier (SU(n) Heisenberg ED, J_s = squeezed exchange ∝ tδ ∝ e^{−2κs}).
   Word labels of length s (n = 2^s) on a literal NN bond get a spread ∝ (s−1)·|e_00 − e_01| from the diagonal
   letter-pair energies alone: exactly zero only for a letter-blind diagonal. So at fixed bond only O(1) word species
   (generically the two extreme ones) are occupied; PR8 **stands** for growing n at fixed bond, made quantitative.
4. **Candidates** (r6_ov_fusion, r6_ov_wallcarrier) are self-declared controls; scoring agrees with that (§4).

## 1. Regimes, label exchange, label velocity (n = 2 unless stated)

### 1a. Two-body label exchange (`twobody.py`, `transmit.py`; data `twobody.log/json`, `transmit.log/json`)

* [numerical, exact recursion] δ(s,U) := a_odd − a_even (zero-energy scattering lengths of the relative motion;
  s = 1 gives δ = 4t/U, the t-J exchange J = tδ). For a flat step, −d ln δ/ds = 2κ to all printed digits,
  cosh κ = 1 + U/(4t) (U = 0.25 … 16). E.g. U = t: δ = 4, 0.76, 0.19, 0.047 (s = 1..4); U = 4t: 1, 0.067, 0.0048,
  3.4·10⁻⁴. A linear overlap cost U_j = U j/s decays more slowly (rates 0.90/1.27/1.78 at U = 1/2/4).
* [numerical] Transmission |T(k)|² of two unlike rods through the barrier (= label passing; K = 0, relative
  momentum k): over the barrier (U < 4t(1 − cos k)) |T|² = 0.66–1.0, **independent of s** (s = 1..8); under the barrier
  |T|² falls exponentially in s (e.g. U = 2, k = 0.6: 0.56, 0.034, 1.5·10⁻³, 6.4·10⁻⁵ for s = 1..4).

### 1b. Ring ED at fixed squeezed geometry (`gapscan.py`, `summarize.py`; data `gapscan.jsonl`, `summary_table.md`)

N = 6 rods, content (3,3), ring L = 10 + (s − 1)·6 (squeezed length 10, squeezed density 0.6; N_a = 3 odd: closed
shell, unique ground state). gap = E₀(4,2) − E₀(3,3) (label/triplet gap; always equals the second level of (3,3)).
J_equiv = the t-J exchange (J(P − 1) convention, `signs_r4/hierarchy/ed_tJ.py`) giving the same gap on the L = 10,
(3,3) t-J ring. Chord c = ring chord fit, ℓ ≥ 2. dEc1 = E(6,0) − E(5,1) at that L (§2).

| s | U/t | δ | over barrier at k_F? | \|T\|²(k_F) | gap | L·gap | J_equiv | J_equiv/(tδ/2) | chord c | dEc1 (ED) | Δε_c(n=2) est. |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 4 | 1 | no | 0.40 | 0.663 | 6.63 | 0.868 | 1.74 | 2.24 | 1.37 | 2.41 |
| 1 | 8 | 0.5 | no | 0.14 | 0.456 | 4.56 | 0.348 | 1.39 | 2.28 | 0.933 | 0.965 |
| 1 | 16 | 0.25 | no | 0.039 | 0.277 | 2.77 | 0.18 | 1.44 | 2.32 | 0.638 | 0.498 |
| 1 | 32 | 0.125 | no | 0.010 | 0.163 | 1.63 | 0.0964 | 1.54 | 2.36 | – | 0.267 |
| 2 | 0.25 | 4.55 | yes | 1.0 | 0.406 | 6.49 | 0.281 | 0.12 | 2.27 | 1.11 | (FF) |
| 2 | 0.5 | 1.97 | yes | 0.98 | 0.378 | 6.05 | 0.259 | 0.26 | 2.27 | 1.00 | (FF) |
| 2 | 1 | 0.762 | yes | 0.76 | 0.323 | 5.17 | 0.215 | 0.56 | 2.29 | 0.806 | (FF) |
| 2 | 2 | 0.25 | no | 0.16 | 0.223 | 3.57 | 0.139 | 1.12 | 2.33 | 0.521 | 0.387 |
| 2 | 4 | 0.0667 | no | 0.0079 | 0.0985 | 1.58 | 0.053 | 1.59 | 2.38 | 0.273 | 0.147 |
| 2 | 8 | 0.0143 | no | 2.5e-4 | 0.0263 | 0.421 | 0.0129 | 1.81 | 2.44 | 0.168 | 0.0359 |
| 2 | 16 | 0.00253 | no | 5.9e-6 | 0.00424 | 0.0678 | 0.00208 | 1.65 | 2.49 | – | 0.00577 |
| 3 | 0.5 | 0.699 | yes | 0.98 | 0.188 | 4.13 | 0.114 | 0.33 | 2.31 | 0.51 | (FF) |
| 3 | 1 | 0.188 | yes | 0.98 | 0.143 | 3.15 | 0.0829 | 0.88 | 2.38 | 0.378 | (FF) |
| 3 | 2 | 0.0364 | no | 0.030 | 0.0758 | 1.67 | 0.0388 | 2.13 | 2.46 | 0.204 | 0.108 |
| 3 | 4 | 0.00478 | no | 1.2e-4 | 0.0165 | 0.363 | 0.0081 | 3.39 | 2.51 | 0.104 | 0.0225 |

(k_F = π·0.6/2 is the per-species squeezed Fermi momentum, used only as the scale for "over/under the barrier".)

* [numerical] **Under the barrier the label energy scale tracks δ:** J_equiv/(tδ/2) = 1.1–3.4 while δ varies over
  2.5 decades (0.25 → 0.0025); the slow drift upward with s is expected because δ is evaluated at the band bottom
  while the relevant collision energies are higher (smaller κ) [heuristic]. s = 1 (Hubbard) gives 1.4–1.7 at these
  sizes, i.e. the Hubbard → t-J map at equal settings already carries this O(1) factor (three-site terms, finite U).
* [numerical] **Over the barrier the label gap saturates**: at s = 2, δ grows 6× from U = 1 to 0.25 but the gap
  moves only 0.32 → 0.41; L·gap = 4–6.5, compared with 10 for free fermions on the L = 10 squeezed ring:
  v_label = O(v_charge).
* Label velocity [heuristic, from the two items]: v_label ≈ v_F·min(1, C·tδ/v_F) ∝ e^{−2κs} under the barrier;
  this is the velocity hierarchy of `signs_r4/hierarchy` with J/t ↦ δ(s,U).
* Single size only for the gap; gaplessness is inferred from (i) the SU(2) symmetric strong-coupling map
  (squeezed Heisenberg AF with J_s > 0 since δ > 0) [heuristic/recalled] and (ii) the t-J calibration below, not
  from a size scaling of these ED gaps. Ground content at ε = 0 is the equal content (3,3) in every row (`pr8.jsonl`).

### 1c. Entanglement and calibration vs SU(n) t-J at equal settings

* [numerical] n = 2: t-J ring L = 10, (3,3) (= the squeezed lattice of the rods table): chord c = 2.30, 2.33, 2.37,
  2.39, 2.39, 2.40 for J/t = 1, 0.3, 0.1, 0.03, 0.01, 10⁻³ (`data/calib_tJ_n2_L10.log`). Rods: 2.22–2.51 over the
  whole table, drifting up by ≤ 0.3 as δ decreases 2000× (true c = 2 for both; the rods ring is longer, L = 16–22,
  with a different short-distance structure). **The reading is robust to the velocity ratio**, as in the t-J
  hierarchy study; no reading falls towards 1 when labels become slow.
* [numerical] n = 3: Hubbard SU(3) (s = 1) ring L = 10, N = 9, (3,3,3), U = 4: chord 3.40 (t-J (3,3,3) L = 10:
  3.50 from `signs_r4/hierarchy`; true c = 3). U = 16: 3.54 (§5).
  Rods n = 3 with s ≥ 2 at N = 9 are beyond ED here; N = 6 rings are open-shell (ground multiplets degenerate
  across contents (2,2,2)/(3,2,1)/(3,3,0) to 10⁻¹³ at s = 2, U = 4), so no n = 3, s ≥ 2 c is quoted.
* Estimator caveats (adversary MB2, accepted): OBC fits at L ≤ 32 overestimate (Hubbard L = 32 read 2.67);
  `gapscan_n3_ring_shell_degenerate.log` and `gapscan_obc.log` (n = 3, L ≤ 16) are not c estimates. The previous
  instance's OBC n = 3, s = 2 run (U = 4, 8) was stopped by me on resumption (over the core budget, estimator
  unusable at L = 16).

### 1d. Where the mixed label liquid fails even with SU(n) (and without it)

* [recalled g-ology + heuristic] Weak coupling (over the barrier): the label sector is gapped (Luther–Emery-type)
  when the backscattering g₁ ∝ V̂(2k_F) = U sin((2s − 1)k_F)/sin k_F < 0 (k_F = πρ_real/n). For s = 1 never; for
  s = 2 when 1 + 2cos 2k_F < 0, i.e. π/3 < k_F < 2π/3, real density n/3 < ρ < 2n/3 (n = 2: ρ > 2/3). The ED geometry of §1b (real density
  0.375/0.27 for s = 2/3) has g₁ > 0. DMRG probe at ρ ≈ 0.82, s = 2, U = 4: no gap resolvable at L ≤ 32 (§5), so this regime is untested numerically.
* [numerical, inherited; adversary verdict "stands with correction"] Label-dependent overlap cost (like pairs
  U + dV): like-favouring dV < 0 demixes, unlike-favouring dV > 0 Ising-locks n = 2 (XXZ Δ > 1). Ring ED
  (`contact_ed.py`, N = 6): s = 2, U = 4 ground content leaves (3,3) at dV ≈ −1.2 (dV/U = −0.3); s = 3, U = 2 still
  (3,3) at dV = −0.25. The heuristic window |dV|/U ≲ (contact.log) 0.15, 8.5·10⁻³, 6·10⁻⁴ at s = 2, 3, 4 (U = 4)
  shrinks ∝ e^{−2κs}: SU(n) must hold to the label energy scale tδ, the same exponential as §2.

## 2. PR8: species self-energy spread (exactly conserved labels, global ground state over all contents)

Model: add Σ_a ε_a N_a. Contents are exactly conserved, so the ground state is min over all contents of
E(content) + ε·content. Δε_c = largest spread for which every species is present.

* **n = 2, exact on the ring** (`pr8.py`, `data/pr8.jsonl`): Δε_c = max_k [E(N,0) − E(N−k,k)]/k; at every (s,U) in §1b
  the maximum is at k = 1 (dEc1 column). Finite-size caveat: (6,0) is open-shell on the fermionic ring while (5,1)
  can choose its charge twist; on the t-J L = 10 ring the same quantity is 0.301 + 1.77·J (J = 10⁻⁹ … 0.1,
  `calib_tJ_pr8_*.log`): an L-dependent offset 0.30 that vanishes as L → ∞ and is **not** label physics. So ED dEc1
  at these sizes overstates the tolerance; the J-proportional part is what survives.
* **Label sector, any n** (`heis_pr8.py`, `data/heis_pr8.jsonl`): the J → 0⁺ label Hamiltonian of SU(n) rods/t-J is the
  SU(n) Heisenberg ring J_s Σ P (Ogata–Shiba squeezing [recalled]); no charge-twist artefact. ε_a = a·Δε/(n−1):

  | n | N (sizes) | Δε_c / J_s (linear spread) | Δε_c / J_s (one species raised) |
  |---|---|---|---|
  | 2 | 8, 12, 16, 20 | 4.00 (all N; = saturation field, exact) | 4.00 |
  | 3 | 9, 12, 15 | 2.18, 1.80, 2.24 | 1.82, 1.24, 1.72 |
  | 4 | 8, 12 | 1.30, 1.13 | 0.76, 0.50 |
  | 5 | 5, 10 | 1.18, 0.58 | 1.38, 0.56 |
  | 6 | 6 | 0.77 | 1.00 |

  [numerical, small N] Δε_c ≈ (16–18)/n² · J_s (n = 2..5 at the largest N), the same 1/n² law as free fermions.
* **Over the barrier / weak coupling** (`ff_pr8.py`, `data/ff_pr8.log`): n free species at total density ρ,
  Δε_c(lin) → (3πρ/2n)² t = 2.25 (πρ)² t/n² [proved: elementary, Σ_a k_{F,a} = πρ with 2t(1 − cos k_{F,a}) =
  Δε (n−1−a)/(n−1)]; exact values e.g. ρ = 0.6: n = 2, 4, 8, 16, 64 → 2.62, 0.60, 0.136, 0.032, 0.0020 t.
* **Rods** [heuristic, combining the above]: J_s = ρ(1 − sin 2πρ/(2πρ))·J_label with J_label ≈ J_equiv (§1b), so
  Δε_c(n, s, ρ) ≈ (16/n²)·ρ(1 − sin 2πρ/2πρ)·J_label ≈ (16/n²)·0.69·(1–3.4)·tδ(s,U)/2 at ρ = 0.6, ∝ e^{−2κs}/n²
  under the barrier, and ≈ 2.25(πρ)²t/n² over it. Last column of the §1b table: n = 2 value 2.78·J_equiv
  (e.g. s = 3, U = 4: 0.022 t; s = 2, U = 16: 0.006 t). Overall Δε_c ≤ 2.25 π² ρ² t/n² ≤ 22 t/n² in every regime [heuristic; audit item 89].
* The attack's "mixing gain ~ ρ³/n² per length" is confirmed in form: tolerance per particle ~ (energy scale of label
  motion)/n², energy per length ~ ρ × that.

### 2a. What a literal NN bond gives word labels of length s

[proved, elementary, for the diagonal part] If an object's label is a word w ∈ {0,1}^s stored on s consecutive
sites and the bond has diagonal letter-pair energies e_xy, then ε_w ⊇ Σ_i e_{w_i w_{i+1}}. Comparing 0^s, 1^s,
0^k1^{s−k} and (01)^{s/2} shows the spread vanishes for all s iff e_00 = e_01 = e_10 = e_11. With only the letter-flip
symmetry (e_00 = e_11, e_01 = e_10), ε_w = (s−1)e_00 + k(e_01 − e_00), k = number of letter changes: linear in k, so the
cheapest class is k = 0 or k = s − 1 — **two words** — and the next class is |e_01 − e_00| = O(1) higher, vs a
tolerance ≤ 22t/n² (and ∝ e^{−2κs} under the barrier). Word-dependent kinetic dressing adds further O(t) spread unless
hopping is letter-blind.

Implication for growing n at fixed bond [heuristic, uses T1 of round 5 / construction R1, recalled]: n = 2^s word
species can all be occupied only if the bond is exactly letter-blind (diagonal and kinetic) to accuracy ~ e^{−2κs}t/4^s.
An exactly letter-blind bond conserves the squeezed letter string and either freezes the word order (wallcarrier
tw = 0: Δε = 0 exactly but no passing) or lets letters leak between words (tw ≠ 0: words not conserved). A tolerance
that shrinks with s cannot be met by a fixed generic bond, and the exact way to meet it removes passing. **PR8 stands.**

## 3. Literal candidates (`score_cands.py`, `data/score_cands.jsonl`)

No `construction/HANDOFF.md` exists at the time of writing; the two `candidates/r6_ov_*.py` bonds are scored. Full
ring Hilbert space (C⁴)^L (all contents at once, bosonic tensor-product chain = the literal d = 4 chain), default
couplings, lowest 8 levels.

| bond | label conservation (Krylov) | global ground space, L = 6 / 8 | lowest gaps L = 6 / 8 | score |
|---|---|---|---|---|
| r6_ov_fusion | broken at 3 objects: only 2 additive invariants (n₂ − n₃, n₁ + n₃) for 4 labels (construction docstring; adversary CS2 + own check "stands") | unique; local-state densities (0.25, 0.25, 0.25, 0.25) — a dense soup, not a dilute label gas | 0.864 / 0.629 (L·gap 5.2 / 5.0) | gapless, but at most 2 conserved label charges + carrier: no growing-c content |
| r6_ov_wallcarrier, tw = 0 | squeezed {0,1,2} word conserved: words protected, order frozen | 3-fold; vacancy density 0.50, wall density 0.03 / 0.12 | 0.218 / 0.100 (L·gap 1.3 / 0.8, falling faster than 1/L) | Δε_w = 0 exactly (letter-blind diagonal) but labels cannot pass: frozen order, splitting only by the squeezed twist (O(t/L²)) — the PR8/T1 dichotomy of §2a, realised |
| r6_ov_wallcarrier, tw = 0.5 | words not conserved (walls slide through payload) | 1 / 2-fold; wall density 0.17 / 0.25 | 0.215 / 0.174 | no word labels to count |

[numerical, L ≤ 8 only; L = 10 dense ED did not finish within 10 min with the Kronecker builder.] Neither bond is a
growing-c candidate, consistent with their own docstrings and the adversary.

## 4. Response to adversary/ATTACK.md

* **PR8** — agreed and quantified (§2): tolerance ≈ (label energy scale)/n², ≤ 22t/n² in all regimes and ∝ e^{−2κs}
  under the barrier; literal word spread O(1)·(s−1) unless the diagonal is exactly letter-blind. Every content
  statement here is a global minimum over all contents (rods n = 2, 3; Heisenberg n ≤ 6; candidates over the full
  Hilbert space).
* **heis_pr8 verdict "stands"** (adversary reproduced D_c to 6 digits with independent code) — caveats accepted:
  the squeezed ring omits the charge-twist coupling, and n = 3 values are non-monotone in N (finite size); the
  1/n² law is therefore quoted as an approximate fit at small N, not an asymptotic result.
* **MB1** (rigid rod hop is not NN at d = 4) — accepted; nothing here is a d = 4 claim. The model's role is to give
  the label energy scale and tolerances any literal bond would have to beat.
* **MB2** — accepted: the OBC n = 3 and the degenerate-ring numbers are not quoted as c; all c readings in §1c are
  closed-shell rings compared with the t-J reading at the same size; dmrg.jsonl Hubbard L = 32 (2.67) not used.
* **contact.py verdict "stands with correction"** — accepted; quoted only as an order-of-magnitude window (§1d),
  with the ED crossings reported. The window ∝ e^{−2κs} is the same scale as the PR8 tolerance: both say SU(n) and
  equal self-energies must hold to the label exchange scale tδ.
* **PR5** — no Casimir estimates used. **PR7** — n = 3 at filling 1/3 avoided (N = 9 on L = 10).
* **PR2** — the regimes in §1d (V̂(2k_F) < 0, demixing, Ising locking) are where U(1)^n alone does not save the
  liquid; outside them PR2's "loss of SU(n) not fatal by itself" is consistent with our data but untested here.

## 5. Late runs

* [numerical] n = 3 calibration, Hubbard SU(3) ring L = 10, N = 9, (3,3,3): chord c = 3.40 (U = 4), 3.54 (U = 16)
  vs t-J (3,3,3) L = 10: 3.50 (true c = 3). Label gap L·gap = 6.23 (U = 4), 1.84 (U = 16) (`gapscan_n3_N9.log`).
* [numerical, inconclusive] §1d probe, DMRG OBC s = 2, U = 4, χ = 96 (`dmrg_g1*.log`): real density ≈ 0.82
  (V̂(2k_F) < 0 window): L·gap = 3.38 (L = 24, N = 20), 3.48 (L = 32, N = 26) — no label gap resolvable at L ≤ 32
  (U = 4 is not weak coupling, and a Luther–Emery gap would be exponentially small). Control ρ ≈ 0.43: L·gap = 0.54,
  0.69 (slow labels, under the barrier). OBC c fits from these runs are not used (MB2).

## Files

* `rods.py` — SU(n) soft-rod ring/open ED (species-major JW, fermionic boundary sign), fermionic entanglement.
  `test_rods.py` — free-fermion / Hubbard checks.
* `twobody.py` (δ = a_odd − a_even), `transmit.py` (|T(k)|²), `contact.py` (heuristic dV window), `contact_ed.py`.
* `gapscan.py` (ring label gap + chord c), `summarize.py` (→ `data/summary_table.md`).
* `pr8.py` (rods, all contents), `heis_pr8.py` (SU(n) Heisenberg, all contents), `ff_pr8.py` (free fermions).
* `score_cands.py` (literal candidates, full Hilbert space). `dmrg_rods.py` (TeNPy, n = 2 OBC), `cfit.py`.
* Calibration logs `data/calib_tJ_*.log` were produced with `../../signs_r4/hierarchy/ed_tJ.py` (unchanged).
