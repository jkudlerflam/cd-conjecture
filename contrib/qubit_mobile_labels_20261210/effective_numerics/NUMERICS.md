# Effective numerics: label exchange in the leading constrained model

> **Caveat after adversarial review:** the phenomenological X differs from the derived ε⁸ exchange (5↔7 with centre-of-mass shift), and J_c is not converged in L. See [../README.md](../README.md) §3.


Claude Opus 5.5 for Sal Pace, 2026-12-10. Part of [the mobile-label study](../README.md). Tags: **[proved]** means a
complete argument is given here. **[numerical]** means exact diagonalization (ED) with the scripts below. **[heuristic]**
means an interpretation that is not proved. Every number comes from finite rings with **at most N=7 (m=4) or N=8 (m=3)
particles**. No thermodynamic-limit claim is made unless it is tagged [proved].

## 0. Bottom line

1. **[numerical]** At J=0 and tau=0 (the literal leading model H_m) the ground states at fixed density are the m
   translated single-residue vacua, with E=0 exactly. Charge excitations are quadratic: Δ·L² is constant. A single
   minority label costs about A/L, with A≈49 (m=4, ν=1/8) and A≈40–45 t (m=3, ν=1/6). This 1/L is **not** a linear
   label mode [heuristic: it behaves like N particles each paying a Dirichlet cost of order 1/L², with N∝L]. It barely
   changes when the label-diagonal potentials are switched off: A≈43 at κ=0, so the cost comes mostly from kinematic
   blocking.
2. **[numerical]** Turning on the phenomenological label exchange X (defined below) makes a mixed composition beat
   the ferro vacua at a threshold J_c(L). For m=4: J_c = 1.53, 1.74, 1.80, 1.58, 1.27, 1.26 t at L=16…56. That is
   J_c ≈ 0.4–0.55 V(5), with V(5)=10/3. With the label-diagonal potentials off (κ=0), J_c ≈ 1.0–1.2 t. For m=3:
   J_c = (2.7, 2.7, 2.4, 1.9, 1.5, 1.9) t at L=18…48, against the blocking scale 2t. J_c(L) does not converge, and
   J_c(∞)→0 cannot be excluded.
3. **[proved; numerically checked]** The sign of J is not a bulk property. Let a gauge be the parity of the label
   permutation. It maps J to −J and puts a π boundary twist on every residue species a with N−N_a odd. ED spectra
   agree to machine precision whenever no species is twisted (T5).
4. **m=4, J ≳ 4 t ≈ 1.2 V(5), κ=1 [numerical, weak]:** the ground composition is the most balanced one. Three
   quantities are roughly 1/L for L=40–56: the gap to other compositions (L·Δ≈35–60), the lowest level at T^m-momentum
   π (L·Δ≈18–22), and the smallest-k level (L·Δ≈190–200). The label twist energy is O(1), not exponentially small. All
   of this is *consistent with* gapless, linearly dispersing modes, but four things are missing. (a) Charge and label
   modes are not separated. (b) There is no c estimate: the entanglement fits fail the c=1 calibration. (c) There are
   only 4–7 particles for 4 species. (d) Doubling the label-diagonal potentials (κ=2, so J≈0.9 V(5)) destroys the
   balanced state: unbalanced compositions appear and the k=π level becomes soft (L·Δ≈2.5–13).
5. **m=3, J=5t [numerical]:** the exchange term does **not** make labels mobile. It locks them into a two-residue,
   period-doubled label crystal. The composition is (0, N/2, N/2). The k=π partner collapses as 2.4, 0.33, 0.16, 0.02,
   0.02, 0.003 (absolute units) for L=18…48. Every other level is ≥1.5 t, and the composition gap is ≈1.5–4 t.
   Pure-vacuum c=0, with 6 translated/symmetry-related vacua (3 residue pairs × period 2). These are vacuum
   multiplicity, not central charge.
6. **tau T1 comparison [numerical]:** the m translated vacua split by amounts that fall roughly exponentially in N.
   For m=4 at γ=0.3: 0.14, 0.022, 0.0086, 0.0019, 0.0009 for N=2…6. For m=3 at γ=0.3: 0.18, 0.024, 0.0039, 0.0007,
   0.0002 for N=3…7. The residue purity stays ≥0.95, and the lowest other level is the quadratic charge magnon. This is
   classical residue order (T→T^m) with no label mode, as the order-N lemma of [ANALYTIC.md](../analytic/ANALYTIC.md)
   predicts.

Answer to the question asked [numerical, finite size]: **in this effective model, labels leave the frozen
single-residue phase only once J is of order the label-diagonal energies** (J_c ≈ 0.4–0.55 V(5) for m=4). A
plausibly gapless, balanced label phase appears for m=4 only when J ≳ 1.2 V(5). It is fragile to the residue-dependent
potentials: doubling them pushes it back. For m=3, strong exchange produces label **order**, not a label liquid.
Nothing here supports a parametrically small J giving mobile labels. That is consistent with the coordinator's
hypothesis, given that exchange_order finds J parametrically smaller than the label-diagonal energies.

## 1. Model

`model.py` is the pure-Python reference implementation and `fastmodel.py` is the numba version.

* **H_m** is section 1 of [DERIVATION.md](../../qubit_resonant_liquids_20261116/DERIVATION.md). The states are
  hard-core occupations on rings with L≡0 mod m. The constraint is that adjacent cyclic gaps satisfy g≥4 (m=4), or
  g≥3 and g≠4 (m=3); this is exactly P3 and P_{not 1,2,4}. There is a hop by ±m with amplitude −t. The potentials are
  m=4: −2λD4 + κ(10/3 D5 + 14/3 D6) + 2tN with t=1, and m=3: −2tλD3 + κ·8G8 + 2tN with t=128/3. The literal model is
  λ=κ=1. `tests.py` reproduces `leading.py` spectra to 2e-13 [numerical]. Throughout, κ is the scale of the
  residue-dependent (label-diagonal) potentials. λ=1 is kept everywhere; λ=0 is used only as an entanglement
  calibration.
* **X (label exchange).** Take two cyclically adjacent particles at x and y=x+g with r = g mod m ≠ 0 and g ≤ R=3m.
  The move is (x,y) → (x+d, y−d) for d ∈ {r, r−m}, i.e. inward by r or outward by m−r, kept only when the result is
  allowed. The Hamiltonian term is −J·X.
  *Justification.* Each particle takes the other's residue. So every N_a, the centre of mass and site inversion are
  conserved, and the gap residue goes r → −r. This is the smallest pair move with these properties: |d|<m means no
  particle can pass another, and d≡r (mod m) is forced by "swap the two labels". X is Hermitian because the reverse of
  (g,d) is (g−2d,−d). Like pairs (r=0) are not acted on. X is a pair *move*, not a pure spin flip, because changing a
  residue requires moving a particle. The range cutoff R=3m and the equal amplitude for the inward and outward moves are
  phenomenological choices that were not scanned.
* **tau T1:** `tau b†_{j+1}b_j + h.c.` with τ = γ t e^{iφ}. We use φ=π/4 for m=4 and φ=0 for m=3, the slices of
  [DETUNINGS.md](../../qubit_resonant_liquids_20261116/DETUNINGS.md).
* **Symmetry sectors.** With X: residue composition (N_0..N_{m−1}) together with T^m momentum. Compositions related by
  a cyclic residue shift (T) or by reflection are degenerate, and one representative is computed. With τ: N and the full
  T momentum. `tests.py` and `tests_fast.py` check that the union of sectors reproduces unsymmetrised ED (5e-13), that
  X is Hermitian, and that X conserves every N_a.

**Sign of J [proved].** Gauge each configuration by (−1)^{inv(w)}, where w is the residue word read from site 0 and inv
counts inversions. A hop by m changes w only when a particle crosses the 0|L−1 cut. Such a crossing moves one letter a
from one end of w to the other, which changes inv by (#smaller − #larger letters). That is congruent to N−N_a (mod 2).
X transposes two adjacent unlike letters, which changes inv by ±1. When an X move crosses the cut, it is a
transposition composed with such a rotation. Hence U H(−J) U† is H(J) with the amplitudes of the moves that carry
species a across the cut multiplied by (−1)^{N−N_a}. Bulk energy densities are equal. Finite rings differ only through
these species twists, which serve as a label-stiffness probe. Numerical check: T5 matches to 1e-13 for compositions
with every N−N_a even.

## 2. Results (all [numerical]; tables in `results.txt`, regenerated by `analysis.py`)

**T1, J=0.** Charge magnon: L²Δ = 512→617 (m=4, L=16–48) and 324→351 t (m=3, L=18–48), so quadratic. Minority label:
L·Δ = 49.0, 50.4, 50.6, 50.2, 49.6, 48.9 (m=4) and 45.3→40.3 t (m=3). For the cyclic-neighbour residue (dr=2), L·Δ
falls from 76 to 57 and appears to approach the dr=1 value [heuristic].

**T2, exchange gain of one minority label.** At small J the gain is roughly linear in J but decreases with L: ≈0.3J at
L=24–48 and 0.2J at L=56 for dr=1. So J_c(L)→0 is not established, and neither is saturation.

**T3, threshold.** See bottom line, item 2. The competing state at J_c is always a single minority label.

**T4, m=4 above threshold.** At J=2–3 the ground compositions are partially polarized and vary with L, for example
(0,0,1,5) or (0,1,3,2). Composition gaps there are 0.02–0.2, an intermediate, possibly phase-separated regime. At
J=4–10 the most balanced composition wins (1111, 1112, 1122, 1222), with the 1/L-like gaps quoted in the bottom line.
The spectrum within the ground composition has two soft points, small k and k=π (T^m momentum π, which equals
physical 2πν), and a hump in between.

**T6, conversion terms (κ).** At J=6, κ=0 gives the same picture as κ=1, with larger composition gaps (L·Δ≈76–97). At
L=48 there is an exact tie between 1122 and 1212. κ=2 gives unbalanced ground compositions and a soft k=π level.

**T7, m=3.** The ferro phase holds up to J≈2t (J_c above). J=3t gives one or two minority labels. J=5t gives the
gapped two-label crystal (bottom line, item 5).

**T8, tau.** See bottom line, item 6. All τ values tested (γ ≤ 0.3) leave the single-residue character intact.

**T9, entanglement.** The fit S = (c/3)ln[(L/π)sin(πℓ/L)] + b fails its own calibration: for the λ=0 single-residue
sector, a free-fermion coarse chain with c=1, it gives c=1.27 (L=32) and 1.44 (L=48). In single-residue sectors S(ℓ)
changes only every m sites, so the effective chain has 8–12 coarse sites. The large-J fits (c≈5.5–6.1) are dominated by
small-N label-counting entropy. **No central charge is claimed.** DMRG (TeNPy) was not attempted, because X has range
3m=12 and changes residues inside a constrained space. That would be the next step for larger N.

## 3. Limitations an adversary should press

* X is phenomenological: its range, the equal inward and outward amplitudes, and the absence of like-pair terms are all
  choices. Nothing here derives J from the microscopic chain; that is `exchange_order/`.
* Densities are fixed: ν=1/8 for m=4 and ν=1/6 for m=3. λ=1 places the J=0 point exactly at the ferromagnetic density
  threshold. Other chemical potentials or λ<1 can change the competition.
* Sizes are N ≤ 7 (m=4) and N ≤ 8 (m=3). Even/odd N and composition-shell effects are visible in every table. The
  statements "≈1/L" rest on 3–4 sizes and should not be read as an exponent fit. L=56 used only near-balanced
  compositions (Σ|N_a−N/m| ≤ 4 for J>0, ≤ 2 for J<0).
* The intermediate regime (J between J_c and ≈4 for m=4, and J≈2–4 t for m=3) was not resolved.

## Files

`model.py`, `fastmodel.py` (models); `tests.py`, `tests_fast.py` (checks); `scan.py` (pure-Python sector scan,
superseded); `fscan.py`, `fscan_sel.py` (sector scans); `jc.py` (threshold); `impurity.py` (single minority);
`tauscan.py` (τ T1); `ent.py` (entanglement); `explore.py` (first exploration); `analysis.py` → `results.txt`;
`data/*.json`. Runtime: every run is under 4 minutes on 4 cores. Set `OMP_NUM_THREADS=1`, because the scans
parallelise with multiprocessing.
