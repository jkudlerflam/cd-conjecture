# Finite-size and weak-coupling numerics for the n = 2 logical model

**Status: WIP.** December 11, 2026. Every number below is tagged
**[exact]** (rational arithmetic from the repo's verifier),
**[numerical]** (floating point, finite size or finite grid), or
**[heuristic RG]** (one-loop or first-order scaling estimates that are not
controlled). Nothing here proves an all-scales statement.

## 1. The model (n = 2, physical controls of COEFFICIENT.md)

`extract_model.py` reruns
[coefficient_check.py](../../d8_microscopic_matching_20261207/coefficient_check.py)
without changes. It asserts that the archived connected diagonal is
reproduced, and then keeps the **complete** 16×16 order-g⁴ junction
matrix H4 (the repo had published only one connected diagonal entry). H4 is
decomposed **exactly**, over the rationals, into normal-ordered fermion
monomials in the script's JW convention. Up to the large scalar, H4
consists of one-body and two-body terms only. There are no three-body or
four-body terms. **[exact]**

In the units used below, energy is t¹²|T00| with |T00| = 5.487×10⁻²⁰, and
length is measured in cells:

    H = Σ_x [c_x† T c_{x+1} + h.c.] + u N + iχ Σ_x (c_{x0}†c_{x1} − h.c.) + t² Σ_x H4(x,x+1)

Here T/|T00| = [[−1, −0.02501], [−0.005795, −0.0002555]], u = 10⁻⁶ and
χ = 1.01×10⁻⁶. The script `ed.py` reproduces the 16×16 matrix to relative
precision 2.5×10⁻¹⁶. All coefficients come from the repo. None were
invented. The t¹⁶ and higher terms are **not available**. **[exact→float]**

**Two structural facts that the earlier summaries did not show:**

1. **The large interaction is a right-cell parity term.** On the right
   cell, H4 contains a·n_R0 + b·n_R1 + c·n_R0·n_R1 with a = 457047.2,
   b = 457054.6 and c = −914065.2. This is ≈ 4.57×10⁵ × [odd payload parity
   of the cell]. The remaining entries are O(0.1) or smaller. For example,
   the published connected diagonal is 0.1321. **[exact→float]**
2. **The whole Fermi sea lives on a very narrow band.** All four Fermi
   points lie on the orbital-1 band (orbital-1 weight 0.99974):
   k = ±2.71792 and ±0.41253, with v = ±1.82×10⁻⁴ and ±1.77×10⁻⁴. The
   narrow band's extrema are ±3.6×10⁻⁵. The wide orbital-0 band, with
   width 4, is hybridization-gapped at k ≈ ±π/2 (gap 0.0384). Its
   correlation length is ξ_hyb ≈ 2/0.019 ≈ 10² cells. The free filling is
   0.99645 per cell. **[numerical]** (`rg_hf.py` → `rg_hf.json`)

**Consequence.** "Interaction/bandwidth ~ t²" hides very large constants.
The dimensionless forward couplings g_ab/(π(|v_a|+|v_b|)) reach
**6.0×10⁴ t²**. Weak coupling therefore needs t ≲ 10⁻³. The finer margins
below need t ≲ 2×10⁻⁴.

## 2. Fermi-point basis, resonances and margins (`rg_hf.py`)

- **No non-forward quartic is exactly resonant.** Exactly resonant here
  means mismatch < 10⁻⁹; all 4 points have weight ≈ 1, and the 10 pair sums
  are distinct. **[numerical]** The surviving exactly marginal terms are
  therefore g_ab ρ_aρ_b. Their one-loop β vanishes by the standard
  Dzyaloshinskii–Larkin cancellation: the pp and ph bubbles of two
  opposite-chirality branches both equal 1/(2π(|v_a|+|v_b|)), also when
  the velocities differ. **[heuristic RG; standard]** We computed g
  (per t²). Same-chirality pairs have g ≈ −66.6. The time-reversal-partner
  pairs (k,−k') have g = −68.6 and −64.6. The other opposite-chirality
  pairs have g = −0.015. The interaction is **attractive**.
- **Smallest pair-sum gap: Δ_ps = 1.92×10⁻⁴ rad.** This is the Cooper
  channel between the near-time-reversal pairs {±2.718} and {±0.4125}.
  Only χ breaks time reversal (T, u and H4 are real). The next gap is
  0.0221. The pair-tunnelling amplitude is |J| = 66.6 t², about as large
  as the forward couplings. Its first-order scaling-dimension shift is
  **δΔ_J = −1.18×10⁵ t²**, so J is relevant for this attractive sign.
  The mismatch cuts the flow off after ℓ* = ln(Λ0/Δ_ps) ≈ 6.3, with
  Λ0 = 0.1 rad as an assumed linearization cutoff. Requiring |J̃|ℓ* and
  |δΔ_J|ℓ* < 0.1 gives **t < 5.2×10⁻⁴ and t < 3.7×10⁻⁴**.
  **[heuristic RG]**
- **First-order Hartree–Fock shifts at μ = 0 (free sea).** The parity
  term's one-body part (+457054.6 t²) almost cancels against its Hartree
  part (−457032.4 t², since ⟨n0⟩ ≈ ½). The net shift is +22.15 t² on every
  Fermi point, giving |δk_a| = 1.25×10⁵ t² (nearly symmetric under k→−k).
  The margins as functions of t are as follows. **[numerical, first order]**

| Margin | Condition | t limit |
|---|---|---|
| nearest-branch separation 0.825 | \|δk\| < sep/2 | 1.8×10⁻³ |
| narrow-band edge 3.55×10⁻⁵ | shift 22.15 t² < edge | 1.3×10⁻³ |
| pair-sum gap/4 (crude, any shifts) | \|δk\|max < Δ_ps/4 | **2.0×10⁻⁵** |
| actual change of the smallest pair-sum gap | 256 t² < Δ_ps/4 | 4.3×10⁻⁴ |

- **Self-consistent HF at μ = 0** (`hf_scan.py`, 4000 k-points, damped
  iteration from the free sea). F = 2 persists for t ≤ 2×10⁻⁴; the filling
  drops from 0.9965 to 0.9735. At **t = 2.5×10⁻⁴, 3×10⁻⁴ and 10⁻³ the
  iteration converges to F = 1** (2 Fermi points, filling 0.72, 0.62 and
  0.43). At t = 3×10⁻³ it converges to the empty state. **[numerical HF;
  mean-field, not a proof]** In the mechanism, the parity term couples
  orbital-0 charge (wide band) to orbital-1 charge (narrow band). The
  narrow band's compressibility is ~1/(πv) ≈ 1.8×10³. A linear-response
  loop gain ≈ (2at²)²·χ0·χ1 crosses 1 near t ≈ 1.5–2×10⁻⁴.

**Reading.** At the physical n = 2 controls, the perturbative picture
(F = 2, forward scattering only, Fermi points within margins) is
self-consistent only for **t ≲ 10⁻⁴**. Any proof's t0 must lie in this
range. Above t ≈ 2–5×10⁻⁴ the t¹⁴ term predicts a different phase at the
HF and one-loop level (F = 1 or a Cooper-gapped relative mode). This does
not contradict the theorem, which is stated for t < t0. It does show that
at this member the regime is very narrow and is controlled by the
O(10⁵) parity coefficient. That coefficient was not visible in the single
connected entry.

## 3. Finite-size tests (`ed.py`, `filling_scan.py`, `free_ee.py`)

ED was run on rings of L cells (2L modes) at fixed N, with fermion BC
(−1)^(N−1) (the spin-word closing bond), and the minimum taken over an N
window at μ = 0. It agrees with free single-particle sums at t = 0 to
10⁻¹⁵. **[numerical]** Completed: L = 4–6 at t ∈ {0, 1, 2, 3, 10}×10⁻⁴ and L = 7 at t = 0
(`ed_L4-7.json`). The interacting runs at L = 7 (175 s per t on one
core) and L = 8 did not finish within the time budget.

**Main finite-size finding (negative).** These sizes cannot test c = F.
- **Free reference.** We fitted S(ℓ) = (c/3)ln[(L/π)sin(πℓ/L)] + b on the
  free t = 0 ground state, which has c = 2 exactly in the IR. The fitted
  c is 2.4–5.2 for L = 4–16. It is still 3.8 (all ℓ) and 3.2 (ℓ ≥ L/8)
  at L = 128. The approach to c = 2 is governed by ξ_hyb ≈ 10² cells and
  by the narrow-band scale. **[numerical]**
- **Interacting ED.** On L ≤ 8, the μ = 0 particle number of the ground
  state is set by wide-band shell effects (~10⁻³) and by the
  O(a t²/L) Hartree imbalance. Both are much larger than the narrow-band
  scale of 10⁻⁴. For example, at L = 5 the ground state has N = 4 at t = 0
  but N = 2 for 10⁻⁴ ≤ t ≤ 10⁻³. At L = 6 it has N = 5 up to t = 10⁻³ and
  N = 6 at 3×10⁻³. The EE profiles are essentially unchanged from free for
  t ≤ 3×10⁻⁴ at L = 4 and 6. At t = 10⁻³ they change by 3–8%. A Casimir
  fit was not attempted: the required L is ≳ 10³. **[numerical]**
- **What would be informative.** DMRG or VMPS on L ≳ 10³ cells,
  resolving energies of 10⁻⁶ out of O(1) per cell, at t ∈ [10⁻⁴, 10⁻³].
  This would locate the F = 2 → 1 transition that HF predicts. TeNPy and
  quimb are not installed, and this was not attempted in the time budget.

## 4. Microscopic eight-state chain

Blocked. A cell is a wall plus M = 4 bulk sites, which gives 8⁵ = 32768
states; a J = 3 ring has 8¹⁵ ≈ 3.5×10¹³. Independently, the schedule
U = t⁻³⁰ against the band t¹²·5×10⁻²⁰ spans more than 10¹⁸⁰ at t = 10⁻⁴.
This is far beyond floating-point ED.

## Reproduction

The scripts are run in the following order: `extract_model.py` (≈1 s, needs
python-flint and sympy) → `rg_hf.py` (≈4 s) → `hf_scan.py` (≈15 s) →
`free_ee.py` (L ≤ 128 in ≈2 min; L = 256 not completed) → `filling_scan.py` and `ed.py` (seconds to minutes;
set OMP_NUM_THREADS=1 when several run at once). All runs were on a
4-core container. `ed_L4-7.json` and `free_ee.json` were parsed from
the run logs.
