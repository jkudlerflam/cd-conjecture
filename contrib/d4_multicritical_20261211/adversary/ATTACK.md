# Adversarial review: d = 4 multicritical round (counting, constructions_species, constructions_wires)

Status: FINAL for this round (adversary agent, Claude Opus 5.5, 2026-12-11, for Sal Pace). Nothing here has had human
review. All scripts in this folder are my own and import nothing from teammates' code (`sp4ops.py` is shared only
between my own scripts). Microscopic d = 4 everywhere.

## Most serious objections (read first)

* **counting M1 headline overreaches (scope broken, theorem stands).** The theorem is correct for Q = Σ_j ω^j q_j with
  one *fixed Hermitian* q. It does not cover modulated charges whose on-site operator rotates with j. Explicit non-frozen
  counterexample: Q = Σ_j (cos θj S^x_j + sin θj S^y_j) (Hermitian, abelian, non-uniform, ω = e^{iθ} non-real) is
  conserved by the translation-invariant NN bond h = (1⊗e^{−iθS^z}) h_0 (1⊗e^{iθS^z}) for any S^z-symmetric
  SU(2)-invariant h_0 (spin-3/2 Heisenberg, or the Sp(4) bond P + K/3), with [H, S^x_0] ≠ 0 (X1). Equivalently
  Q = Re Σ ω^j q_j with non-Hermitian q = S^−; the solution space of [H, Σ ω^j S^−_j] = 0 is 19-dimensional, as for
  ω = 1. The sentence "the only exact abelian selection rules that could kill the short hops identically are modulated
  charges, which freeze a NN chain unless uniform or staggered" must be restricted.
* **counting H2 locality justification is false for degenerate multiplets.** "|a_j| ≤ C(Kε)^j, true when each
  application of the perturbation moves the object by at most one site" fails when the object has an internal
  multiplet that is split at the same order as it hops. A band that is one eigenvalue branch of H(k) = ε(A + Be^{ik} +
  h.c.) (n × n, nearest-neighbour hop, first order, ν = 1) has up to 2n Fermi points: 4 for n = 2, 6 for n = 3
  (X3). Consequences (i)–(iii) of H2 (≤ 1 Fermi pair per untuned band; m pairs need flatness through order m − 1) hold
  only for bands from a non-degenerate unperturbed object.
* **wires W3 conclusion stands, but the README's resolution of the Martins tension is incomplete and its level reading is
  inverted.** My own ring ED (L = 8, 12, velocity-free ring entanglement) gives c = 3.05 (SU(4)), 3.00 (integrable
  λ = 1/3), 3.01 (λ = 1). The Casimir data do not discriminate: with Martins' exact velocities π and π/3 (units of
  P + K/3), c = 1 + 1 and c = 1/2 (at π) + 5/2 (at π/3) give the same amplitude Σ c_i v_i = 4π/3 and the same
  naive single-velocity value 4. So the Sp(4)_1 (five Majoranas, c = 5/2) sector is the **slow** one and the singlet
  Majorana is fast; the README's "consistent with the singlet going slow" is the wrong way round (X5).
* **wires W6 model is not the SU(3|1) supersymmetric point.** The coded bond (t = J = 1, V = 0) differs from −Π_graded
  by exactly |00⟩⟨00| (X6): it is −Π_graded + n^h_j n^h_{j+1} (a unit holon–holon repulsion). It is therefore not the
  integrable Sutherland/Schlottmann point. The c ≈ 3 reading may well survive (generic filling 3/4), but the label and
  the "integrable" tag must go, or the run must be redone with V adjusted by −1 on |00⟩.
* **wires W2 misses zigzag decoupling.** Exact decoupling at d = 4 is not only h_A⊗1 + 1⊗h_B. The NN bond
  h = h_1(A_j, B_{j+1}) + h_2(B_j, A_{j+1}) decouples into two wires A_0B_1A_2B_3… and B_0A_1B_2… , each a
  **period-2 (dimerised) d = 2 NN chain** with alternating bonds h_1, h_2 (spectrum check to 5e−14, X4). Hence
  "c > 3 at d = 4" is at most as hard as "c > 3/2 for a 2-periodic d = 2 NN chain", a strictly larger class than the
  translation-invariant d = 2 question stated in W1/W2. (Still only two wires, so the no-growth statement stands.)

## Verdict key

stands / stands with correction / broken / not checkable (this round).

## Standing checklist

As in `../../d4_nn_unbounded_20261211/adversary/ATTACK.md`: boundary artefacts; microscopic d; family vs member; label
motion; locking; velocities; coefficients; no-go hypotheses with counterexamples just outside them.

---

## Part A: counting/README.md

### A-P1 parameter counts — **stands**
`param_mine.py` (60 s) recomputes every row from scratch (null spaces over the 256 Hermitian basis elements,
telescoping terms x⊗1 − 1⊗x restricted to symmetric ones, gauge = rank of i[x⊗1+1⊗x, h] modulo removed terms, Sp(4)
generated as usp(4) = {x Hermitian : xᵀΩ + Ωx = 0}, Ω the singlet form). All 15 rows agree exactly, including 224,
37/59/99/81, 30, 23, 56, 14, 2, 24, 9, 2, 1, 0. Minor wording: "phys" ignores discrete identifications and complex
conjugation; fine as a dimension count.

### A-P2 — **stands** (trivial given T; T correctly tagged heuristic).

### A-P3 operator enumeration — **stands**
Recounted by hand: with U(1)+inversion, dim-2 = 2N (velocity) + N(2N−1) (density–density) + N(N−1) (inter-band
Cooper) = 3N²; no U(1)+inversion, dim-2 = 4N + N(2N−1) + N(N−1) + 4N(N−1) (charge ±2) + N(N−1) (charge ±4) =
8N² − 3N = 5, 26, 63, 116, 185, 270 as tabulated. Correction to wording: "no inversion" must mean no inversion **and
no time reversal**: any real bond has E(k) = E(−k), so K_{aR} = −K_{aL} automatically and the Cooper/pairing
operators return. Make this explicit in the first bullet.

### A-P4 — **stands** (rank part); "must be Fermi-type" correctly tagged heuristic. Add the twisted charges of X1 as a
further (harmless) loophole: they are on-site-gauge-equivalent to uniform ones.

### A-F1 one-site defect, ≤ 2 rank B ≤ 6 — **stands with correction (wording)**
Proof checked: the determinant of A − μ + zB + z^{−1}B† is a Laurent polynomial with exponents in
[−rank B, rank B] (more than rank B columns taken from B are dependent), roots counted with multiplicity bound
simultaneous crossings; B is the 3×3 site-p → site-1 block. Own test (`misc_checks.py`, p = 1, 200 random
sector-preserving bonds): max 6 = bound, attained. Correction: the sentence "the exact one-particle physics of a d = 4
NN chain never has more than 3 Fermi pairs, whatever crystal background it moves in" must say "whatever **product**
background"; entangled (MPS) backgrounds and defects that are not single-site are outside F1 (F2 covers only compact
objects over product backgrounds). Note also that for p > 1 "product state is an eigenstate" allows single-site
off-diagonal terms that cancel between bonds; invariance of the one-defect span is then a genuine extra hypothesis
(as stated), not automatic.

### A-F2 — **stands** (weak bound, hypotheses explicit).

### A-H1 — **stands** (the counterexample to the naive criterion is correct; lemma proof checked).

### A-H2 valuation lemma — **stands with correction**
The lemma itself (Hurwitz on a strip, Rolle on the circle) is correct under its hypotheses. Two corrections:
1. The parenthetical justification of the locality bound is false for objects with an internal degenerate
   multiplet (X3): a first-order, nearest-neighbour-hopping n×n Bloch problem has eigenvalue branches whose Fourier
   coefficients are all O(ε) (ν = 1, D = ∞), and a single branch has up to 2n Fermi points (found 4 for n = 2, 6 for
   n = 3, `h2_multiplet.py`). Restrict H2 and consequences (i)–(iii) to non-degenerate unperturbed objects, or replace
   2ν by 2nν (n = internal multiplicity at zeroth order), which is what F2's rank bound gives.
2. "For small ε" is family-dependent (ε_0 depends on C, K): the lemma says nothing about a fixed-coupling member. E.g.
   a_1 = ε, a_3 = −Cε³ with Cε² > 1/9 has 6 Fermi points at ν = 1. State that H2 constrains weak-coupling limits only.
The m(m−1)/2 condition count is correctly tagged heuristic.

### A-H3 — **stands** (recalled theorem).

### A-M1 modulated charges — **theorem stands; headline and scope broken**
* Proof steps (a)–(d) checked line by line; correct (partial trace over site 2 kills [h, 1⊗q]; components of h with
  nonzero ad_{q⊗1} eigenvalue are u⊗1; u + v off-diagonal and commuting with q vanishes).
* Own numerics (`modcharge.py`): generic Hermitian q, L = 3, ω = e^{2πi/3}: 28-dimensional solution space, as in the
  README; q = S^z: 28.
* **Counterexample just outside the hypothesis (X1):** Hermitian, abelian, non-uniform charge
  Q = Σ_j (cos θj S^x_j + sin θj S^y_j) is conserved ([H,Q] ~ 1e−15 at L = 3, 4, 5, θ = 2π/L) by the translation-
  invariant NN bond (1⊗R_θ) h_0 (1⊗R_θ)†, h_0 any U(1)_z-invariant bond conserving total S^x (spin-3/2 Heisenberg, Sp(4)
  P + K/3), while [H, S^x_0] ≠ 0: not frozen. Such charges are Re Σ ω^j q_j with q = S^− non-Hermitian; they are not of
  the form Σ_j f(j) q_j with one q, so Corollary (i) as literally stated survives, but the summary sentences in the
  Verdict and after the numerics ("no exact abelian modulated selection rule can make the short-range hops vanish
  identically in a non-frozen NN chain") are not proved.
* Required edit: state M1 for fixed Hermitian q; add the twisted class Q = Σ_j (g^j q g^{−j})_j, which is mapped to a
  uniform charge by the on-site gauge twist U = Π_j g_j^j (this preserves NN-ness and translation invariance when
  [h, g⊗g] = 0, shifting momenta by the twist); conjecture (not prove) that every non-frozen modulated abelian charge
  is of this twisted-uniform or staggered type.

### A-M2 — **stands** (same lemma with ω = 1 and open boundary).

### A-S1 (counting) species alignment — **stands** (heuristic, tagged).

### A-L1 anomalies — **stands**. Stacking argument correct; it is explicitly a lower-bound-only statement.

### A-G1 — **stands** (recalled/heuristic parts tagged).

### Overclaim scan (counting)
The Verdict paragraph is careful ("None of this bounds c in general"). Only the M1 sentence and the F1 "whatever
crystal background" sentence need narrowing (above).

---

## Part B: constructions_species/README.md

### B-S1 superadditivity — **stands** (on the infinite chain)
E_{n+m} ≤ E_n + E_m holds with E_n = inf of the n-particle spectrum over all K (separate the clusters; the hard-core
cap of 3 per site does not interfere). It need **not** hold for finite-ring minima (kinetic 1/L² and interaction
1/L shifts), so finite-ring e_n tables (B1, B3) test it only up to O(1/L) — say so.

### B-S2 stoquastic ⇒ minima at K = 0 — **stands**
PF + translation averaging is correct on rings (spin basis, no fermion signs). Own check (`misc_checks.py`): random
stoquastic U(1) bond, L = 6, every charge sector n = 1..17 has its ground state at K = 0. The "resonance is not a
species" reading is correctly tagged heuristic.

### B-S3 window lemma — **stands** (one-line identity verified).

### B-S4 dipole counting — **stands**. A U(1)-conserving bond term on (j, j+1) changes D by Δq_{j+1} ∈ [−3, 3]; an
n-cluster hop changes D by n. Bandwidth estimate heuristic as tagged; it assumes a gap Δ inside the cluster, which
fails exactly near the collapse line.

### B-S5 — **stands** (time reversal alone already forces single-valley minima to K ∈ {0, π}; reflection not needed).
Case check: {1,2,3} fails via 1+1+1 vs 3 and 1+1 vs 2; with {1,3}, any n ≥ 4 has decompositions with total momenta
nK_1 and nK_1 + (K_3 − K_1), covering both values when K_3 ≠ K_1.

### B-B1/B2/B3 numerics — **stands with correction (not rerun)**
The "molecules with binding 0.04" in B3 are diagnosed on L = 12–14 with a bound-state threshold δ = 0.02. Two-body
scattering states on such rings are shifted by O(1/L) ~ several 10^−2; binding 0.04 is not resolved. Write "bound or
unbound; not resolved at L ≤ 14". This strengthens, not weakens, the negative verdict.

### B-L1 integrable analogues — **not checkable this round; flag**
"The count is capped by the rank" is [recalled] and I could not verify it. Rank-1 higher-spin (Takhtajan–Babujian /
Frahm–Yu–Fowler-type) chains in a field are the natural test case for several string seas at rank 1; if they host
more than one sea the cap is d − 1, not the rank. Downgrade to "recalled, unverified" and drop "capped by the rank".

### B overclaims
"Three robust species is the natural ceiling of this mechanism at d = 4" and "c = 3 = d − 1 at best" are heuristic (no
search beyond n ≤ 6–10, L ≤ 16); tag them [heuristic]. No statement reads as a general bound on c.

---

## Part C: constructions_wires/README.md

### C-W1 composition — **stands** (trivially exact; conditional on the d = 2 leg, as the README says).

### C-W2 — **stands with correction**
"A d = 4 site splits into at most two factors" is right, but exact decoupling also occurs with **crossed** factors:
h = h_1(A_j, B_{j+1}) + h_2(B_j, A_{j+1}) gives two wires that are *dimerised* d = 2 chains (X4; on odd rings they join
into one wire of length 2L). Add this case: the reduction is to "c > 3/2 for a period-2 d = 2 NN chain", which is
strictly weaker than the translation-invariant d = 2 question. Conversely, the c–d conjecture at d = 4 implies
c ≤ 3/2 for every period-2 d = 2 NN chain. Direct-sum (sector) decoupling gives nothing new (ground state lies in one
sector). The "effective wires" sentence is correctly heuristic.

### C-W3 Sp(4) line c = 3 — **stands with correction**
* Integrability: Yang–Baxter verified for R(u) = u(u+3) + (u+3)P − uK (residual 3e−14; κ = −3, ±3/2 fail), giving
  h ∝ P + K/3, i.e. λ = 1/3 as stated (`sp4ops.py`).
* Independent c (`ring_ed.py`, own Lanczos, U(1) sector, ring entanglement S(L/2) at L = 8, 12, no velocity input):

  | λ | S(4), L=8 | S(6), L=12 | c = 3ΔS/ln 1.5 |
  |---|---|---|---|
  | 0 (SU(4)) | 2.5055 | 2.9182 | 3.05 |
  | 1/3 (integrable) | 2.5538 | 2.9594 | **3.00** |
  | 1 | 2.7156 | 3.1219 | 3.01 |

  At L = 12 the λ = 1/3 profile S(l) sits 0.03–0.04 above the SU(4) one for every l (λ = 1: up to 0.2). c = 2 would need ΔS ≈ 0.27, observed 0.41.
  Small sizes: a slow crossover cannot be excluded by this alone, but two independent methods (FES and ring
  entanglement) now agree.
* Martins tension, resolved more precisely: the Bethe-ansatz velocities (π and π/3 in units of P + K/3) fix only the
  Casimir amplitude A = Σ c_i v_i. A = 4π/3 is produced both by (c = 1 at π) + (c = 1 at π/3) [Martins] and by
  (c = 1/2 at π) + (c = 5/2 at π/3) [team]; both give naive single-velocity c = 4. Team data agree: v(12) = 0.500 in
  their normalisation equals 1.054 in P + K/3 units (π/3 = 1.047), and A from their naive c = 4.18 is 4.41, equal to my
  two-size fit (E0/L at L = 8, 12 → A = 4.41). So Martins' c = 2 is a sector-assignment issue, not a different
  Hamiltonian or sign; the velocity-free entanglement picks 1/2 + 5/2. Required edits: (1) say this; (2) replace
  "consistent with the singlet going slow" by "the five-Majorana Sp(4)_1 sector is slow (v = π/3), the singlet fast
  (v = π)"; (3) keep [numerical] and note the small ±0.3 FES scatter cannot distinguish 3 from 5/2 — the ring
  entanglement (3.00) is what excludes 5/2 at these sizes, weakly.
* The opposite-sign check (frustration-free, not a CFT) was not redone; it does not matter for the resolution above.

### C-W4, W5 — **stands** (consistent with the above: the naive Casimir uses the slow velocity).

### C-W6 SU(3|1) t-J — **stands with correction (label wrong)**
`tj3.py`'s bond at t = J = 1, V = 0 is −Π_graded + |00⟩⟨00| (X6). Not supersymmetric, not integrable. c ≈ 3 at
density 3/4 is plausible either way but was not measured at the true SUSY point (which needs an extra −|00⟩⟨00|).
Fix the label, or rerun. The heuristic d − 1 counting is fine as a heuristic.

### C-W7 — **stands** (Ising in transverse + longitudinal field has only c = 1/2 critical lines; rest heuristic).

### C overclaims
"Decoupled wires cannot make c grow at fixed d = 4" — true for exact decoupling (including zigzag); keep "effective
wires" heuristic. "The question 'c > 3?' is at most as hard as 'c > 3/2 at d = 2'" should read "… for a period-2
d = 2 NN chain" (W2 correction).

---

## Scripts (this folder; 4 cores)

| file | what | runtime |
|---|---|---|
| `sp4ops.py` | spin-3/2 projectors, swap, K; Yang–Baxter test for κ = ±3, ±3/2 | < 1 s |
| `ring_ed.py MODEL λ L…` | own numba Lanczos on rings (U(1) sector), ring entanglement; outputs `ring_sp4_*.json` | L = 12: 2.5–5 min |
| `modcharge.py` | M1 solution-space dims; spiral counterexample (X1) | 15 s |
| `param_mine.py` | P1 table recount | 60 s |
| `misc_checks.py` | F1 p = 1 Fermi bound; S2 PF momenta; W2 zigzag spectrum; W6 −Π_graded diff | 20 s |
| `h2_multiplet.py` | H2 multiplet counterexample (X3) | 30 s |

Labels X1 (spiral charge), X3 (multiplet band), X4 (zigzag), X5 (Sp(4) velocity assignment), X6 (t-J bond) are the
items above.

---

## Round 2 (2026-12-11): period2_qubit (R1–R8) and three_flavour_valleys (V1–V5)

Claude Opus 5.5, adversary. Own code only (`r2_*.py` below); nothing imported from the teammates' folders.
Verdict tags: **stands**, **stands with correction**, **broken**.

### period2_qubit

**R1 (one-particle U(1) bands): stands.** The most general U(1) (ΣZ-conserving) two-qubit bond is diagonal plus
t|01⟩⟨10| + h.c. with complex t (DM/chiral hops included). ZZ, bond-dependent Z and staggered fields only enter
ε_A, ε_B. So the 2×2 Bloch form is exact, and |t_o + t_e e^{iK}|² = |t_o|² + |t_e|² + 2|t_o t_e| cos(K + φ) is a
single harmonic. One well per band, and the bands cannot overlap (they can only touch, at Δ = 0, |t_o| = |t_e|). Other
on-site U(1) embeddings (Σ q_j Z_j) reduce to this by on-site X flips, or to purely diagonal bonds. The only edge case is
t_o t_e = 0: flat bands, decoupled dimers, c = 0. Scope: dilute one-particle gas only (as stated).

**R2 (stoquasticity): stands with correction.** The open-chain gauge argument is correct: a tree graph with hard-core
bosons has no signs, and complex phases are gauged away. On rings it is sign-free only when the total flux
Π_b(−t_b/|t_b|) = 1. Otherwise the ground-state gauge momentum moves by Φ/L, which is harmless as L → ∞ but should be
said. **Overreach:** Perron–Frobenius fixes only the *global* minimum of each object's band at gauge momentum 0. It
does not make composite-object bands (bound pairs, or the period-2 pair bands) single-well. "U(1) routes look closed"
must stay [heuristic]. It is not a consequence of stoquasticity.

**R3 (≤ 4 Fermi points at second order): stands.** With my own SW, the range-3 coefficients are exactly 0 (t_A3 = 0),
and adjacent pairing is absent in the blockade manifold. det(h(K) − μ) is then a degree-2 trigonometric polynomial.
The BdG determinant has degree 4, so ≤ 8 zeros and c_free ≤ 2 holds with pairing too. Scope: second-order effective
model only.

**R4 (zero-momentum pairing cancels "only on the uniform line and the r-surface"): broken (the "only").**
`r2_sw_period2.py` is an independent bitstring second-order PT. It reproduces every coefficient of the README (uniform:
t_AB = 0.1875, t_AA = 0.125, e = 0.75, D = 0; p_e = −0.9: D = −0.004687). The two-path amplitude is exactly

  D_AA = −[ p̄_o d_e / J_o + p̄_e d̄_o / J_e ] / 4,  D_BB = −[ p̄_e d_o / J_e + p̄_o d̄_e / J_o ] / 4

(the pair energy is 4J_b on the bond that holds the pair). For real couplings, D = 0 ⇔ **p_o d_e J_e = −p_e d_o J_o**.
This is a codimension-1 hypersurface in (d_o, d_e, p_o, p_e, J_o, J_e). The README's r-surface is only its J_o = J_e
slice. Explicit counterexamples to "any other period-2 choice gives D ≠ 0": J_e = 1.2, d_e = d_o/1.2, p_e = −1
(D = 0 to machine precision, with t_BA = 0.156 ≠ t_AB); J_e = 1.5, p_e = −0.8, d_e = 0.8 d_o/1.5. (Complex points such
as d_o = δe^{ib}, d_e = δe^{−ib} also give D = 0 but are gauge copies of the uniform line.) Also note that the
"uniform line" cancellation needs J_o = J_e: d_o = d_e, p_e = −p_o, J_e = 1.2 gives D = −0.0078. Fix: state the full
surface and drop "checked at 3 points ⇒ any other choice".

**R4b / R6 (window "shrinks", "no robustness gain"): stands with correction (metric confounded).** Along the J-modulated
D = 0 surface at δ_o = 3/16, the c_free = 2 fraction of the lower 60% of the band reaches **0.44** (J_e = 1.5,
p_e = −1.6), **0.52** (J_e = 2, p_e = −2) and **0.57** (J_e = p_e·(−1) = 2.5, d_e = δ). The uniform candidate gives 0.34
(my code; README 0.32; r = 0.8 → 0.13, r = 0.6 → 0.037, matching R4b). The fraction is not a robustness measure,
because it is set mainly by the direct-hop / NNN-hop ratio. The uniform chain itself gives 0.48, 0.60, 0.74, 0.87 at
δ = 0.15, 0.125, 0.10, 0.08. Those large-window period-2 points just raise p²/J on one bond, which is like lowering δ. So
"period 2 gives no gain" is defensible only after matching the effective hop ratio. As written ("shrinks monotonically
away from the uniform line"), it holds only on the r-slice. Comparisons at fixed δ should be redone at a fixed
t_AB/t_AA ratio, or dropped. The negative verdict survives: no period-2 point beats the uniform family at a matched ratio.

**R5: stands** as a statement about generic real deformations of the *effective* model. The title "Real period-2
deformations … gap the free model" should say "generic (off the D = 0 hypersurface of R4)". The full-chain reading is
[heuristic], as tagged.

**R7: stands with correction (label).** The algebra is right. a_{2m−1} = X X (odd), a_{2m} = Y Y (even) form an
anticommuting chain (TFIM 1, J/h = J^y_e/J^x_o). b: Y Y (odd), X X (even) form TFIM 2 (J/h = J^x_e/J^y_o). They
commute, and Z_jZ_{j+1} = −a_j b_j. But the coupling is λ_o (field·field) + λ_e (bond·bond) with λ_o = J^z_o ≠ λ_e = J^z_e,
and the two Ising ratios differ. That is a **generalised, asymmetric, non-self-dual AT**, and it equals the standard
(Kohmoto–den Nijs–Kadanoff) AT only on a submanifold. "c ≤ 1 on its critical line" for the generic case is
[recalled/heuristic], not covered by the AT result. Retag.

**R8: stands** (correctly labelled inconclusive).

### three_flavour_valleys

**V1: stands.** A U(1)^3 on a d = 4 site is a maximal torus, so its charges separate the four states. Up to on-site basis
change these are n_1, n_2, n_3, and any product vacuum is a basis state. The one-object sector keeps its flavour, so with
NN hops the band is a single harmonic and has 2 Fermi points.

**V2: stands; the scope note sharpens it.** `r2_v2_words.py` enumerates all 24 off-diagonal two-site basis operators
allowed by Z2^3 (flavour parities). Exactly 6 of them break the reduced word: the exchanges |ab⟩⟨ba|, a ≠ b. aa ↔ bb
and aa ↔ 00 preserve it. The word counts are 1, 3, 6, …, 3·2^{n−1}, total 382 at L = 7 (matches). So "exchange is
required" is correct **given Z2^3**. If only S3 is imposed, |ab⟩⟨00| or on-site |a⟩⟨b| also break the word. Add
"under Z2^3".

**V3 (≤ 2 + 2 = 4): stands as [heuristic], with two corrections.** (i) c_label ≤ 2 for the squeezed 3-label chain *is*
the c–d bound at d = 3, which is unproven. It is also in tension with the team's own premise that the d = 2 two-valley
chain beats c ≤ d − 1. State "≤ 2 + c_label, with c_label ≤ 2 assumed (c–d at d = 3 for the squeezed chain)". (ii) "Six
channels … require double occupancy (d ≥ 5)" is unsupported. Label transmission here happens through the exchange J at
adjacency, with no doublon. Factorisation needs J_eff ≪ E_F, i.e. roughly J t/V² ≪ t, which is true at V/Δ = 4, J = 1
(≈ 0.01) but is a parameter condition and not a d-count. Collisions between particles in valleys ±k₀ occur at finite
relative momentum, so the "fully reflecting at k → 0" argument does not cover them. Only lattice impenetrability (no
passing without J) does. Different-momentum valleys per flavour cannot arise in the S3-symmetric bond, because t2 is
flavour-diagonal with equal amplitude (checked).

**V4: stands.** My independent second-order PT (`r2_v4_sw.py`, open L = 9, d = 4) gives t2 = −Δ²/(2V + 2ε0) exactly
(−0.20833, −0.14368, −0.125 at hz = 1.2, 1.74, 2.0) and the single-particle cost f exactly (0.544 at n_f = 1,
hz = 1.74; 2.672 at n_f = 3). The minimum over hz > 1 at n_f = 3 is **f = 2.2106 at hz = 2.135**. Caveat to add: for
hz ≲ 1.5 the expansion parameter Δ/(4(hz − 1)) ≥ 1/2, so "≥ 2.2 for all hz > 1" is a second-order statement. The ED onset
between hz = 1.0 and 1.4 happens exactly where SW is invalid. This is consistent with the conclusion but is not derived
from it.

**V5: stands** (the readings are appropriately hedged: no c is claimed).

### Overclaims to fix

- period2_qubit R4: "only … r-surface" becomes "on the hypersurface p_o d_e J_e = −p_e d_o J_o (real)".
- R4b/R6: compare at a matched t_AB/t_AA ratio, not at a fixed δ.
- R7: say "generalised AT", and tag the c ≤ 1 claim recalled/heuristic.
- The Verdict's "Real period-2 deformations of the candidate gap the effective free model completely" needs "generic".
- three_flavour_valleys Verdict "no c > 3 reading" / "c ≤ 4" is conditional on c–d at d = 3 for the label chain.

### Round-2 scripts

| file | what | runtime |
|---|---|---|
| `r2_sw_period2.py` | own second-order PT for the period-2 qubit chain; D, t, e coefficients | 2 s |
| `r2_cfree_window.py` | c_free = 2 μ-window fraction (D = 0 points) | 5 s |
| `r2_scan_D0.py` | uniform-vs-δ and J-modulated D = 0 surface window scans | 2 min |
| `r2_v2_words.py` | Z2^3-allowed operators that break the reduced word; word counts | 20 s |
| `r2_v4_sw.py` | d = 4 second-order PT: t2, single-particle cost, min f | 5 s |

## Round 3 (2026-12-11): period2_qubit/DMRG.md (iDMRG on the J-modulated D = 0 surface)

Method: I read DMRG.md, the committed `dmrg/logs`, `ladders.txt`, and the author's scratch directory `/tmp/p2run`, which
holds the full outputs. I re-ran the author's `an2.py` on `/tmp/p2run/out3` and ran no new DMRG. I applied the required
edits to DMRG.md directly, each marked "(corrected after adversary round 3)".

### Incomplete work found (session cut-off)

- **The committed data were stale.** `collect.sh` had last run at 08:24. `logs/B_21835.log` and `logs/B_2184.log` were
  empty. The repo had no files for h = 2.1815 or 2.183, nothing at χ ≥ 96 for 2.1825, and no point-C scan. Yet the table
  quoted these rows. The full runs had finished in `/tmp/p2run`, and C finished during this audit. **Fixed:** I re-ran
  `collect.sh` (96 npz, 21 logs), which regenerated `ladders.txt`.
- §(4) Point C was the placeholder "(filled below if the scan finished)". **Fixed:** filled from `scanC32.log`, χ = 32
  only. Result: κ ≤ 7e−4 everywhere and ξ collapses at h ≈ 2.65. No c is claimed.

### Spot-checks

- A, h = 2.000: fit 1.020 ± 0.002 and local c 1.12, 1.03, 1.01, 1.02 **reproduce**. The pair amplitude −0.29 also
  reproduces.
- B, h = 2.1825: the table's "1.886 (χ ≤ 96)" was the author's interim value. With the χ = 128 run it is **1.958 ±
  0.046** (local 1.79, 1.92, 1.87, 2.20). Every step from χ = 64 up has conv=False (320-sweep cap).
- B, h = 2.1815: listed as part of the "c ≈ 1.9 sliver". **Wrong.** The local c reads 2.17 → 2.98 → 3.40 while κ
  collapses 0.157 → 0.025 (dlnκ/dlnξ = −4.5 at 64→96), with conv=False. This is a crossover in which the state is
  still changing, not a c ≈ 2 reading.
- B, h = 2.183: 1.65, 1.50, 1.66, fit 1.59. This reproduces, and I added the missing values.

### (1) Fairness of the comparison: **partly stands, needs scoping**

- The hop ratio is matched at A (1.51 against 1.50). It is not matched at B (1.21, δ ≈ 0.15). The author compares B
  with both δ = 3/16 and δ = 1/8 and with the width in units of t_AA, which is acceptable.
- The protocols are **not** the same. The uniform width 0.0075 (1.780 to h_I = 1.7875; d2 README) comes from χ ≤ 256
  iDMRG plus open chains to L = 256, where c reads 1.7 to 2.7 across the wedge. At B, only one point reaches χ = 128,
  sweeps are capped, and most χ ≥ 48 runs did not converge. The calibration at U was done at χ ≤ 64 with converged runs.
  So the B criterion (c ≈ 2 at χ ≤ 128) is stricter than the uniform one, and that **biases the B width low**. Under
  the uniform's structural definition (the κ-ordered, slowly decaying region between κ → 0 and κ locking), the B wedge
  is at most ≈ 2.1805 to 2.183. The width is then 0.001 to 0.003, and the 0.0015 gap between 2.180 and 2.1815 limits it.
  That is still ≲ 0.02 t_AA against 0.06 t_AA. **The qualitative verdict at B survives** with a factor of 2 to 3 of
  slack, but "c ≈ 1.9 at 2.1815 to 2.1825, width ≲ 0.002" is incorrect as written.
- The uniform width is not obviously overestimated. Its lower edge is fixed by open-chain c stepping from 1 to 2 at
  1.778 to 1.780. The uniform wedge may itself be a long crossover (d2 README), which affects both sides the same way.
- At A the grid is Δh = 0.002, which is coarser than B's sliver. A B-sized c ≈ 2 window could fall between grid points.
  The A claim stands only through κ = 0 at every χ = 48 scan point and the flat c = 1 ladder. Wording was fixed.

### (2) "Large NNN pair amplitude ⇒ D = 0 not a property of the ground state": **unsound as stated**

On a period-2 chain the one-site translation that makes ⟨σ⁺_iσ⁺_{i+2}⟩ odd at U is broken explicitly. A nonzero local
amplitude is therefore symmetry-allowed and generic. It is a UV expectation value and does not measure a coupling in
the IR effective theory, let alone a relevant one. The data also do not show the amplitude tracking c: it is about
−0.10 at the c ≈ 2 point 2.1825 and about −0.20 at c ≈ 1.1 (2.175). The defensible statement is weaker: no symmetry
protects the cancellation D = 0, so higher orders can generate D_AA. The claim was retagged from [numerical] to
[heuristic] and reworded in the Verdict and the Density section. A real test would use the long-distance q = 0 pair
correlator, or check whether the B window moves or widens when a higher-order D is tuned.

### (3) Tagging and scope: **mostly stands, scope line added**

The header tags every c as finite-χ, χ ≤ 128. I added an explicit scope paragraph covering four points, one D = 0
parametrisation each, iDMRG only, χ = 32 only at C, the conv=False runs, and the cross-protocol comparison. The local-c
column header was mislabelled: the first value is 32→48, not "χ 48→" as the A table implies. It is now labelled.

### Required edits (applied in DMRG.md)

1. Verdict B bullet: c ≈ 2 at the single point 2.1825 (1.96 ± 0.05, χ ≤ 128, capped sweeps). 2.1815 is a crossover.
   Width 0.001 to 0.003 (grid-limited) against a uniform width from a stronger protocol.
2. NNN-amplitude bullet: tagged [heuristic], stated as "not symmetry-protected", not "not a property of the ground state".
3. Table B: 2.1815, 2.1825 and 2.183 rows corrected and completed. Column header fixed.
4. §(4) C filled (χ = 32 only, no c).
5. Main objection: convergence flags, the Δh limits at A and B, and the protocol mismatch.
6. Files: data refreshed from `/tmp/p2run`.

Still open (not fixable without new runs): χ = 128 at 2.1815 and 2.183, a finer grid in 2.180 to 2.1815, a C ladder,
and an open-chain check at B.
