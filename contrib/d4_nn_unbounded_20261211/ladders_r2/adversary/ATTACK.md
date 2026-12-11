# Adversarial review: round 2 (ladders whose labels mix)

Status: FINAL as of the session restart that stopped the agent (items Z1, M1, Q1, E1–E3 reviewed; later effective runs not reviewed). Adversary agent, Claude Opus 5.5, 2026-12-11. Nothing here has had human review.
All scripts in this folder are my own and import nothing from teammates' code.

## Most serious open objections (read first)

1. **mixing (FINAL) m = 3 "requirement (2′) is met in a window": stands only for two of the three residues (M1).**
   At finite density the ground state of the m = 3 mixing point selects a pair of adjacent residues and expels the
   third. Three-residue sectors lie above the two-residue ones at every V in the window and every (L, N) tested
   (N = 6, 8; L = 24, 30, 36; the effective team's L = 36, 48 landscapes agree); at L = 24 the balanced
   three-residue sector (2,2,2) is even above the single-residue one. The teammates' own N = 4 data
   already show 022 < 112. So the m = 3 point gives at most a two-label mixture, not three miscible labels. The
   summary sentence must say so.
2. qubit_emulation (FINAL): the range-3 period-2 "mixed unbound" strips bind at finite density ((0,3,3) at −0.3t to
   −1.0t for N = 6, Q1). Range 3 gives no mixing window at all; the m = 3 point needs range 4 = generic d = 4.
3. m = 3 point hierarchy: blockade 1 against dynamics ≈ 42r⁶ with r ≲ 0.01 needed for the sector splittings to beat
   the O(r) literal correction (the mixing README's own caveat). Any report of the m = 3 point must carry it.
4. effective (WIP): every m ≥ 4 all-residue mixing result uses λ_like D_m, a range-(m+1) term on the d = 4 chain, so
   it is not a NN family (E2). Its finite-density behaviour also contradicts the stated λ ≥ 3t threshold.
5. effective (WIP): the fitted m = 3 label chain (c_label = 2.03, three labels mixed) contradicts direct ED of the same
   ladder, whose ground content is two-residue at every L = 24–48, with a gap scaling like the label energy (E3).

## Verdict key

stands / stands with correction / broken / not yet checkable.

## Standing checklist (from round 1, applied to every claim)

1. Microscopic d: count every physical state; blocked or encoded d is not microscopic d. A zig-zag/period-2 qubit
   emulation must be checked as a literal qubit Hamiltonian (rung term = diagonal term, identical legs).
2. Family vs member: couplings fixed before L -> infinity; state how they scale with m.
3. Label motion: conserved label order gives zero label velocity; check exchange order.
4. Demixing: compare all residue contents at the same N, at more than one L; small sizes hide phase separation.
5. Locking cosines allowed by exact symmetries, umklapp at commensurate filling.
6. Velocities: multiple small velocities make Casimir c read Σ c v / v_min.
7. Effective models: compare with the literal ladder at two or more r; check that the next order does not restore
   like-label preference.
8. Coefficients: hierarchies such as r^6 hidden in notation; count real parameters; report max/min ratio.
9. Precision: eigenvalues spanning many orders need mpmath.

## Z1. candidates/r2_qubit_residue_zigzag.py: literal qubit Hamiltonian = blocked d=4 bond

Claim (docstring): `bond(variant='onesite')` is the blocked d=4 NN bond of the one-site-invariant range-3 qubit chain
H = Σ_j [P(j,j+2) + r⁶(τ hop(j,j+1) − μ n_j + W n_j n_{j+1})], and `variant='period2'` is the round-1 residue ladder.

Verdict: **stands.** `zz_literal.py` builds the qubit ring of n = 2L qubits directly from the docstring formula (my own
embedding; P(j,j+2) as a 3-qubit term with identity in the middle) and compares the full spectrum with the d=4 ring of
L = 5 sites built from `bond()` (used as data only). Max spectral difference 2e-14 to 6e-14 for both variants at
(m,r,τ,μ,W) = (4,0.3,1.3,0.5,0) and (3,0.2,0.7,−0.3,1.1). Microscopic d: the one-site variant is a genuine
translation-invariant qubit chain of range 3 (d=2); the period-2 variant is range 3 with a two-site unit cell, which is
d=4 only after blocking. Label claim for 'onesite' (diagonal hop shifts the qubit index by one, so j mod 2m is not
conserved) is correct at the level of the move set; it is a control, not a candidate.

## M1. mixing/README.md §3, Summary bullet 1: m = 3 mixing window

Claim: "m = 3: requirement (2′) is met in a window, at the few-body level [numerical] ... Mixed-residue sectors are
then lowest, with no bound clusters, at N = 3 (L = 48, 72) and N = 4 (L = 36, 48)." Window Vp = Vm ∈ [−2.1, −2.31]t at
τ = t, W = 10t, X = −2t.

Verdict: **stands with correction (only two residues mix).**
* Reproduction: my own leading model (`effc.py`, numba, written from the leg operators of
  qubit_resonant_liquids DERIVATION.md and the contact definitions; the m = 3 leg is checked against the literal qubit
  leg at L = 12 with deviation 14.3 → 3.6 r⁶ units at r = 0.06 → 0.03, i.e. O(r²)) gives at L = 36, N = 4, V = −2.2t:
  004 0.5787, 013 0.4659, 022 0.3115, 112 0.3446, identical to theirs. m = 4 point (τ=1, X=2, V=−2, L=32): 0022
  0.8611, identical.
* **Finite density** (`m3_density.py`, `m3_density2.py`; energies in t, +Nτ shift):

| V/t | L, N | single (0,0,N) | two adjacent (0,N/2,N/2) | three residues |
|---|---|---|---|---|
| −2.2 | 24, 6 | 2.803 | **1.699** | 222: 2.928, 123: 2.482 |
| −2.2 | 24, 8 | 5.281 | **1.934** | 233: 4.849, 134: 3.230 |
| −2.2 | 36, 6 | 1.616 | **0.936** | (dim 3.5M, not run) |
| −2.1 | 30, 6 | 2.081 | **1.474** | 222: 1.920, 123: 1.798 |
| −2.3 | 30, 6 | 2.081 | **1.044** | 222: 1.460, 123: 1.351 |
| −2.1/−2.3 | 24, 8 | 5.280 | **2.277 / 1.585** | 233: 5.17 / 4.51 |

  The two-residue balanced sector wins everywhere; adding the third residue costs energy, and at L = 24 the (2,2,2)
  sector lies above the single-residue sector (at L = 36, 48 it lies between: effective/data/land_m3_*, e.g. L = 48,
  N = 6, V = −2.2: 033 −5.399 < 123 −5.350 < 222 −5.334 < 006 −4.929, unshifted). The third-species cost per
  configuration falls with dilution (L = 24 → 48 at N = 6: about 1.2t → 0.065t), as expected for density-cubed
  energies, but it never changes sign in the data. Their own N = 4 table already has 022 < 112 at every
  V. Reading: in m = 3 every unlike pair is Δ = ±1, but the contacts Vp, Vm and X are chiral in the leg index
  (Vp needs res(B) = res(A)+1), and a liquid using all three residues cannot satisfy all its contacts; the gas picks
  one adjacent pair. **(2′) is met for two labels, not three.** Since m = 3 was already a single member, the
  consequence is that this class gives at most a two-label mixture at d = 4, which is no better than two legs.
* Bound clusters: all energies listed are positive at these sizes, so no cluster below threshold is seen, but positive
  E at fixed small L does not exclude a dense (0,1) molecular solid; not tested further.
* Literal ladder: the README's own caveat (splittings 0.03–0.1t equal the literal error at r = 0.03; needs r ≲ 0.01,
  i.e. blockade : dynamics ≈ 1 : 42r⁶ ≈ 1 : 4e-11) stands and must be in the report.

## M2. mixing §1 "complete class of leading inter-leg terms [proved]" and §2 m = 4 Δ = 2

* Class: **stands** for real couplings. Re-derived by hand: on two rungs a blocked leg allows at most one particle per
  leg, so states are 0, 1 or 2 particles; content-preserving two-particle moves are only (A_x,B_{x+1}) ↔ (B_x,A_{x+1}),
  and every conditioned rung hop meets a blocked same-leg pair. Loophole not discussed: complex phases. A uniform
  rung phase is gauged away (B → e^{iφ}B), but a complex X = |X|e^{iθ} is not removed by that gauge; untested.
  Also outside the class by definition: terms at an order lower than r⁶ that change the leg manifold, and
  non-content-preserving terms.
* Δ = 2 above like (m = 4): **stands.** `m4_delta2.py`, L = 60, N = 2, E·L²: τ = 0.1/1/3/10, W = 0: like 21.9/122/185/225,
  Δ=1 241/354/373/381, Δ=2 270/396/413/420; W = 1000: like 171/228/239/244, Δ=2 unchanged. Same ordering as theirs at
  L = 128.
* "Label words with neighbours differing by ±1 give c ≤ 1" is a heuristic, fine as tagged.

## M3. mixing §5 zig-zag incompatibility [proved]

**Stands.** In the one-site-invariant chain the rung and diagonal carry the same term, so τ comes with an equal
B_x → A_{x+1} hop that shifts x mod m (Z1 confirms the qubit bookkeeping).

## Q1. qubit_emulation/README.md (FINAL): zig-zag, Néel attempt, range-3 mixing

* §1 range/period classification of blocked bonds [proved]: **stands** (checked by hand: chain distance between A_x
  and B_{x+1} is 3, so any term touching both is range 4; X touches four distinct qubits). Literal identity of the
  round-1 ladder with a range-3 period-2 qubit chain: **stands** (Z1).
* §2c one-site-invariant chain loses residue labels: **stands.** The band 2 − 2cos(2mk) + 2τ cos k − μ has its
  2m-fold valley set split at order τr⁶ with a unique minimum at k = π for τ > 0 (checked by hand). It is a control.
* §3 lemma (one-body labels need all hop displacements in gZ) [proved]: **stands as scoped** (single band,
  T-invariant vacuum). The many-body extension is correctly tagged heuristic. Not covered: a T-invariant vacuum
  with several one-particle bands (internal states), where the lemma's hypothesis fails.
* §3 Néel attempt fails at order r⁴: **stands.** `neel_mine.py` (own construction of
  H'' = Σ[n_{j+1}P(j,j+2) + (1−n_{j+1})P̃(j,j+2)], 12 qubits, full spectrum): no zero mode, 52 levels below r²,
  lowest levels 1.61e-4 (r = 0.1) and 1.00e-5 (r = 0.05), ratio 16 = 2⁴, as stated.
* §4 range-3 period-2 mixing (Vp = X = 0): **stands, and is stronger than stated.** My model reproduces their strip
  points (τ = 0.3t, W = 10t, Vm = −1.5t, L = 36, N = 4: 022 0.1794, 013 0.3388, 004 0.4748, 112 0.5940). At
  finite density (`r3_check.py`) the two-residue sector **binds**: (0,3,3) = −0.42t (L = 24, N = 6) and −0.31t
  (L = 30, N = 6) at that point; −0.99t / −0.97t at (τ, Vm) = (0.6, −2.5). Three-residue (2,2,2) stays far above
  (+2.18t / +1.33t / +1.96t / +1.10t). So the few-body "mixed unbound" strips are cluster-binding at N = 6: there is
  no range-3 mixing window, even for two labels.

## E1. effective/README.md (WIP): like pair nearly resonant, unlike pairs repulsive (m = 4, no contacts)

Claim: "a_like = −58, −21, −10 at τ/t = 0.3, 1, 3, m = 4, while unlike pairs have a_e ~ +2..+4".

Verdict: **stands** (spot check). From my own L = 60, N = 2, W = 0 ground energies (`m4_delta2.py`) and
cot(kL/2) = −ka with E + 2τ = 4(1 − cos 4k): τ = 1: a_like = −20.6, a(Δ=1) = +1.7, a(Δ=2) = +3.3; τ = 3:
a_like = −9.7. L = 60 is smaller than their L = 100m–300m, so the agreement is at the 5% level, enough for the sign
and ordering. The dilute-gas reading (like labels attract, so demix) is the round-1 conclusion with a two-body reason.

## E2. effective/README.md §4 bullet 3 and §5: all residues mix with like-pair repulsion λ_like D_m (m = 4, 5, 6)

Claim: "At small rung hop τ ≤ 0.1t (m = 4, 5) and τ ≤ 0.03t (m = 6), λ_like ≥ 3t mixes all residue differences";
"m = 4 (τ = 0.1, W = 1000, λ_like = 10, λ_un = −1): c_label = 3.17 (N = 48, χ = 500)".

Verdict: **outside the problem's class; the "λ ≥ 3t" threshold is broken at finite density; λ = 10 reproduced.**
* **Locality.** λ_like D_m = λ Σ n_x n_{x+m} on each leg couples rungs m apart: on the d = 4 chain it is a range-(m+1)
  term, not nearest neighbour, for every m ≥ 2. The README says "not a literal NN term", but a construction whose
  growing-m mechanism needs a range-(m+1) term at the same order as the dynamics is not a d = 4 NN family at all; at
  growing range the question is trivial. The literal source suggested (q-detuning α) is not derived. λ_un is also
  phenomenological. **No m ≥ 4 mixing claim in this workstream is about a NN d = 4 Hamiltonian.**
* Reproduction (`effc.py` with λ D_m added, `m4_lam.py`): m = 4, τ = 0.1, W = 1000, λ = 10: L = 48, N = 4:
  1111 < 0022 < 0112 < 0202 (my energies = theirs + Nτ); L = 32, N = 8: 4400 14.590, 4040 14.712, 8000 16.779
  (= theirs + 0.8). 2222 at L = 32 is beyond my basis size (no momentum resolution), so I take their 12.03 + 0.8.
* **Finite density** (`m4_lam2.py`, all contents): at λ = 10, four-residue sectors win at L = 24, N = 6 for
  τ = 0.1, 0.3 and even 1 (1122 lowest), and at L = 28, N = 6, 7 (1122, 1123). But at **λ = 3** (the claimed
  threshold), L = 24, N = 6: 0033 6.127 ≈ 0303 6.127 ≪ 0123 7.382: **only two residues mix**. With W = 0, λ = 10 all
  contents lie within 0.002 of each other (a jammed, nearly classical regime) and the single-residue sector is only
  0.17 above. The two-body criterion does not carry over to finite density at λ = 3.
* Conversely, at τ = 1 (where the two-body table says m = 4 demixes even at λ = 1000t) the four-residue sector 1122
  is lowest at L = 24, N = 6, λ = 10 (16.038 vs single 17.611). The two-body map is not predictive at these
  densities in either direction. Near-degeneracies such as 1122/1212 (1e-4 apart at τ = 0.1) indicate that label
  exchange is very slow there, so these points are close to frozen label order.
* So within the phenomenological model, all-residue mixing at m = 4 needs λ ≈ 10t ≫ t, W → ∞, τ ≤ 0.1t: three
  tuned non-literal knobs, on top of the r⁶ hierarchy.

## E3. effective/README.md §3, §5: label chains with c_label = m − 1; m = 3 literal point c_label = 2.03

Claim: "a_like > a_e is a mixed label liquid with c_label = m − 1"; "For the m = 3 literal mixing point
(Vp = Vm = −2.25t), c_label = 2.03 (N = 48, χ = 300)".

Verdict: **the uniform-chain statement stands as a statement about the chain; the m = 3 application is contradicted
by direct ED of the ladder.**
* c_label = 2.03 means all three residues mix. Direct ED of the leading ladder model at the same point
  (`m3_dilution.py`, N = 6, units of t, +Nτ): L = 24: 033 1.589 < 123 2.365 < 006 2.803 ≈ 222 2.805; L = 30:
  033 1.153 < 123 1.464 < 222 1.576 < 006 2.081. The effective team's own §6 (L = 36, 48) gives the same order.
  The gap Δ = E(123) − E(033) is 0.776, 0.311 (L = 24, 30, V = −2.25), 0.142 (L = 36, V = −2.3), 0.049
  (L = 48, V = −2.2). Δ·L³ = 10700, 8400, 6600, 5400: the gap falls like the label energy scale (ρ³ per particle,
  so ∝ L⁻³ at fixed N), with a positive coefficient that extrapolates linearly in 1/L to about +100, not to a sign
  change. So the two-residue preference is a label-scale effect, not a high-density correction, and the fitted
  label chain (whose ground state mixes three labels) does not describe the microscopic model at these densities.
  The "dilute limit ρ|a| ≪ 1" is also not reached: a_like ≈ −6 rungs and ρ = N/(2L) gives ρ|a| ≈ 0.4–0.75 here.
* Until the label chain reproduces the content ordering of the direct ED, c_label values from fitted chains should
  be reported as properties of the chain, not of the ladder.
* Even taken at face value, c_label is the label-sector c at a velocity ∝ ρ³|G|, far below the charge velocity, so any
  Casimir/finite-size c of the full ladder would read Σ c v / v_min (round-1 failure mode). DMRG of the label chain
  alone avoids this, which is the right tool, but c_even/c_odd = 3.41/2.31 (m = 4) shows the N = 48 fit is ±0.5.
