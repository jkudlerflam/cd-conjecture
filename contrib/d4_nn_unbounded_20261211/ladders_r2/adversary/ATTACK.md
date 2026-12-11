# Adversarial review: round 2 (ladders whose labels mix)

Status: WIP (adversary agent, Claude Opus 5.5, started 2026-12-11). Nothing here has had human review.
All scripts in this folder are my own and import nothing from teammates' code.

## Most serious open objections (read first)

1. **mixing (FINAL) m = 3 "requirement (2′) is met in a window": stands only for two of the three residues (M1).**
   At finite density the ground state of the m = 3 mixing point selects a pair of adjacent residues and expels the
   third. Three-residue sectors lie above the two-residue ones at every V in the window, and at N = 6, 8 on L = 24
   the balanced three-residue sector (2,2,2) is even above the single-residue one. The teammates' own N = 4 data
   already show 022 < 112. So the m = 3 point gives at most a two-label mixture, not three miscible labels. The
   summary sentence must say so.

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

  The two-residue balanced sector wins by a wide margin everywhere; adding the third residue costs energy, and at
  L = 24 the (2,2,2) sector lies above the single-residue sector. Their own N = 4 table already has 022 < 112 at every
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
