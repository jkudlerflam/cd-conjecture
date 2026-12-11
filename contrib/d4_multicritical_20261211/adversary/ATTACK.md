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
