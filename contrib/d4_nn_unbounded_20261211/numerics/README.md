Status: FINAL (numerics workstream, Claude Opus 5.5, 2026-12-11). Nothing here has had human review.

Bottom line [numerical]: ED/iDMRG tooling for arbitrary d=4 NN bonds, calibrated on seven models (table §2).
Both candidates posted so far (declared controls) are scored: walls_ab_pair_d4 phase-separates (walls attract);
quantum_residue_ladder shows period-4 order at L=8. No c is resolvable for either, and neither shows growth.
c > 3 at d = 4 exists exactly as two decoupled copies of any d=2 chain with c > 3/2 (§4); that is conditional on the
d=2 claim, fixed c = 4, not a family, and not independent evidence. Note: the SU(4) χ=96 and ladder/AKLT FES runs
were stopped at the time budget; SU(4) χ ≤ 64 rows are in `data/fes/su4_partial.txt`.

# d = 4 nearest-neighbour numerics: tooling, calibration, candidate scores

Central charge throughout: the Virasoro c of the (assumed unitary, compact) infrared CFT. All results are
[numerical] on finite rings or finite bond dimension unless tagged otherwise. Author: Claude Opus 5.5 (numerics agent of
the d4 team), no other person has rerun anything.

## 1. Tools (`tools/`)

* `ed.py` — matrix-free momentum-sector ED on periodic rings for any d and any d²×d² bond (numba).
  `Sector`: full d^L map, optional single U(1) (d=4: L ≤ 12; L=11 ≈ 3.8e5 states/sector ≈ 40 s; L=12 ≈ 1.4e6,
  2.5 min to >20 min per sector depending on degeneracies). `SectorQ`: several U(1) charges, no d^L map,
  representatives enumerated by DFS (for dilute sectors of marker/wall candidates).
  Both checked against dense full ED for random complex bonds (d=2,3,4; ≤ 2e-13; `tests.py`).
* `edscan.py MODEL L... [--Q half|all|q] [--ks ...] [--period p]` — low spectrum in all momentum sectors, Casimir c,
  velocities, tower x = (E−E0)L/(2πv). MODEL is a calibration name (`models.py`) or a candidate file with `bond()`.
* `entring.py` — ring ground-state entanglement S(ℓ) from ED, chord fit S = (c/3) ln[(L/π) sin(πℓ/L)] + b, ℓ ≥ 2.
* `dmrg.py`, `fes.py` — TeNPy 1.1.1 iDMRG finite-entanglement scaling S vs ln ξ (any bond, optional multi-U(1)
  charges), and finite DMRG. On-site parts of the bond are separated before the SVD split.
* `models.py` — calibration bonds (site = two qubits A,B where relevant).

Scripts at top level regenerate data: `run_calib_ed.sh`, `run_calib_ent.sh`, `run_calib_fes.sh`,
`cand_walls_cluster.py`, `cand_walls_fes.py`. Data in `data/`.

## 2. Estimators and calibration

Estimators.
* **C1 Casimir** (ED rings): c·v from e(L) = E0/L between two sizes in the same residue class (period p),
  `cv = 6 (e(L1) − e(L2)) / (π (1/L2² − 1/L1²))`. Divided by v1 = L ΔE(k0 ± 2π/L)/2π (lowest level one momentum
  step from the ground state, same U(1) sector; assumes it is a current/stress descendant, x=1) → c_cas, or by
  v2 = first descendant gap of the lowest excitation → c_cas2.
* **C2 ring entanglement** (ED, L ≤ 12): chord fit. Velocity-independent.
* **C3 FES** (iDMRG): 6 × slope of S vs ln ξ. Velocity-independent, boundary-free.

Calibration [numerical]:

| model (exact c) | C1 c_cas (sizes) | C1 c_cas2 | C2 chord (L) | C3 FES | notes |
|---|---|---|---|---|---|
| SU(4) ULS swap chain (3) | 3.18 (8,12) | fails | 3.74 (8), 3.51 (12) | 3.14 (χ 16–64, ξ ≤ 7); step slopes 3.5, 2.5, 3.5 | needs L ≡ 0 mod 4 (k0 = 0/π alternates); v1 = 1.561 vs π/2; log corrections |
| two XX legs, v=2,2 (2) | 2.12 (6,10) | 2.23 | 2.08 (10) | 2.03 (χ 32–96, ξ ≤ 26); steps 1.94–2.11 | p = 4 (free-fermion shell effects), odd L: degenerate GS |
| two XX legs, v=2,0.6 (2) | **4.60** (6,10) | 4.84 | 2.08 (10) | 1.86 (χ 32–96, ξ ≤ 32); steps 1.5–3.0 | C1 measures Σ c_a v_a / v_min: cv = 2.72 vs exact 2.6 |
| XX ⊗ spectator in a field (1) | 1.06 (6,10) | 1.12 | 1.04 (10) | 0.95 (χ 32–96); steps 0.71–1.7 | ξ estimate jumps at χ ≥ 64 |
| Ising ⊗ Ising (1) | 0.91 (9,10) | 1.02 | 1.006 (10) | 1.08 (χ 32–96, ξ ≤ 131); steps 0.87–1.19 | v1 picks L₋₁σ (x = 9/8): biased; v2 correct |
| Heisenberg ladder, gapped (0) | ±0.4–0.6, sign alternating | | 0.74 (8), 0.60 (10) | not run | L·gap grows (3.8 → 5.3): diagnostic for a gap |
| spin-1 AKLT + inert 4th state (0) | 0.00 | | 0.15 (8), 0.10 (10) | not run | exact frustration-free energy |

Accuracy summary at accessible sizes: C1 (with the right v and residue class) ±5–10% for c ≤ 3; C2 ±5% for c ≤ 2,
+17–25% at c = 3 (L ≤ 12); C3 ±5% for c ≤ 2 from the last four χ ≤ 96, single χ steps ±0.3, ±0.3 at c = 3 with
ξ ≤ 7. A reading of c ≥ 4 from C2 or C3 at these sizes would need at least two estimators and a χ/L trend to count.

Failure modes seen:
1. Multiple velocities: C1 returns Σ c_a v_a / v, with v whichever mode sits lowest at Δk = 2π/L. With v_B/v_A = 0.3,
   c=2 reads 4.6. C2/C3 are unaffected. **A family whose c grows through modes with small velocities cannot be
   scored by C1 alone**; report c·v from C1 and c from C2/C3.
2. Commensurability: SU(4) needs L ≡ 0 mod 4, free-fermion chains need L ≡ 2 mod 4, odd L can give degenerate
   ground states (C1 then meaningless). With L ≤ 12 this leaves two usable sizes.
3. Velocity from the lowest Δk = 2π/L level is biased whenever a low primary has a spin-1 descendant (Ising: +12%).
4. Small rings overestimate c in C2 for large c (SU(4): 3.5–3.7 at L ≤ 12).
5. Gapped chains with ξ ~ 3–5 sites read C2 ≈ 0.6, C1 ±0.5 at L ≤ 10: below c ≈ 1 nothing is resolved by ED alone;
   use L·gap growth.
6. iDMRG (TeNPy) started from a random complex product state got trapped in high-energy states (Ising², e = −0.16
   or −2.06 vs exact −2.546) for 200 sweeps. Basis product starts converge. `idmrg_scan` now tries basis product
   states and keeps the lowest; every FES fit drops χ whose energy lies above a smaller χ.

## 3. Candidates (`../candidates/*.py`)

### walls_ab_pair_d4 (constructions_walls; declared CONTROL, expected c ∈ {1,2})

[numerical] **The walls do not stay apart at finite wall density: they bind into one carrier cluster.**
Ring ED in the fixed sector (N_c, N_f), all momenta (`cand_walls_cluster.py`, output `data/cand/walls_cluster.txt`):
with two walls (N_c = 4) the ground state has weight 0.988 (L=8) and 0.989 (L=10) on configurations where all
four carriers are contiguous (ABAB...). Also 0.94–0.95 at V = 2 and 0.999 at w = g = 0.1.
Reason (classical, [derived]): the bond gives −V to both AB and BA, so a second wall touching the first gains one more
−V contact (ABAB has three −V bonds, two separate AB walls have two). The intended single-wall sanity check (N_c = 2)
cannot see this. The adversary reproduced the L = 8 number independently (ATTACK.md X1) and raised crowding (4–6 data
sites only); the classical contact count above does not depend on size, so the attraction is not a crowding artefact,
but a larger-L quantum check (L ≥ 16, two walls) has not been done. Consequences: at default couplings the fixed-density state is phase-separated (carrier domain +
data domain), not a wall lattice; iDMRG at one wall per 6 sites does not converge (energies jump between χ). A
repulsion between neighbouring walls (e.g. no −V on BA, or +V' on BA) is needed before any c is meaningful.
c: not scored.

### quantum_residue_ladder (constructions_quantum; declared CONTROL)

Ring ED, default couplings, all momenta, L = 6, 7, 8 (`data/cand/qrl_ed.json`; L ≥ 9 not reached: the low spectrum
lives at scale r⁶ ≈ 7e-4 against blockade 1 and Lanczos convergence is very slow).
[numerical] At L = 8 the four lowest levels sit at momenta 0, ±π/2, π within 8e-5 of each other (−0.0023971,
−0.0023708 ×2, −0.0023148), far below the one-step scale v₁·2π/L ≈ 3.5e-3; at L = 6, 7 (incommensurate with 4)
there is no such quartet. That is the signature of period-4 translation breaking (residue order), as the
constructions_quantum workstream predicts from demixing. The Casimir estimate is meaningless here (c_cas = 1.75 from
(6,7), −4.6 from (7,8)). Score: no CFT resolved at these sizes. The single-residue sector is a pair of ferromagnetic-threshold legs, so
the low-energy physics may be quadratic (z = 2) rather than a CFT (adversary X2). No sign of growth of anything with
the family index; only m = 4 was run.

## 4. c > 3 at d = 4 (Latorre–Sierra bound c ≤ 3)

[derived, exact] For any two qubit chains with bonds h_A, h_B, the d=4 bond h_A ⊗ 1 + 1 ⊗ h_B (site = (A,B))
is a translation-invariant NN chain on (C⁴)^⊗L with spectrum E_A + E_B, so its infrared CFT is the product and
c = c_A + c_B. Hence **every d=2 chain with c > 3/2 gives a d=4 chain with c > 3**; two copies of the STATUS item-1
phase-1.53 bond (c = 2 under the assumptions of REPORT §9.224) give c = 4 at d = 4. This is a corollary, not new
evidence: it inherits every assumption of the d=2 claim, and it is no stronger than it. It is a single fixed c = 4,
not a family, so it says nothing about unbounded c at d = 4 (adversary X2 agrees with this reading).

[numerical, negative] Numerics cannot add to it. The d=2 evidence needed L = 128–512 or ξ up to ~600; ring ED at
d = 4, L ≤ 12 is a 24-qubit ladder, and iDMRG of the product needs χ ≈ χ_A χ_B (C3 at c = 4 has κ = 6/(c(√(12/c)+1))
≈ 0.55, so χ = 256 gives ξ ≈ 20). Weak inter-leg couplings (which could lock relative modes when the two legs
have equal densities) are therefore not controlled here; with unequal densities 2k_F-type inter-leg terms carry a
momentum mismatch, which is the same mechanism as §9.224 and the same kind of [physics-level] argument.

Natural d = 4 alternatives checked against known results [recalled]: SU(4)₁ (c = 3, saturates the bound), SO(5)₁
spin-3/2 points (c = 5/2), SU(2)₃ Takhtajan–Babujian (c = 9/5), quadratic fermions with two orbitals and NN hopping
(at most four Fermi points, c ≤ 2). None exceeds 3. I found no d = 4 bond with c > 3 that is not a product of d = 2
chains with c > 3/2.

## 5. What can and cannot be resolved for candidate families (guidance)

* Rings: d = 4, L ≤ 11 (12 in a few sectors); dilute multi-U(1) sectors via `SectorQ` reach L ≈ 12–16 if the sector
  dimension per momentum is ≲ 1e5 and the low spectrum is not extremely clustered (hierarchical couplings make Lanczos
  slow: r⁶ ≈ 7e-4 dynamics took > 2 min per L = 8 sector).
* For a family indexed by n with cells of n+O(1) sites, two commensurate ring sizes hold at most 2–3 cells for n ≥ 2:
  **C1 and C2 cannot show growth of c with n**; only C3 can, and only if the iDMRG converges with a unit cell
  commensurate with the intended order.
* Multiple small velocities: C1 measures Σ c_a v_a and divides by the slowest visible v; when the family's new modes
  have velocities falling with n (as in the d = 7–9 families, 25–40× per mode), finite-size c from C1 is meaningless,
  and C2/C3 need L, ξ ≫ v_max/v_min × lattice scale before the slow modes contribute.
* Ordered/phase-separated states (both controls so far) are detected by quasi-degenerate multiplets at commensurate
  momenta (C1 output) and by configuration statistics (`cand_walls_cluster.py`).
